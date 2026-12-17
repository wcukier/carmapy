"""``rad_linalg``'s hand-written LU solver (no LAPACK), against numpy and
scipy's LAPACK ``getrf``."""
import shutil
import subprocess
import textwrap
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg

# Some BLAS builds (numpy 2.x on macOS Accelerate) raise FP flags inside
# matmul on finite inputs with finite, correct results. A genuine NaN or inf
# still fails every comparison below.
pytestmark = [
    pytest.mark.fortran_probe,
    pytest.mark.filterwarnings("ignore:.*encountered in matmul:RuntimeWarning"),
]

REPO_ROOT = Path(__file__).parent.parent.parent
RT_SRC = REPO_ROOT / "src" / "CARMA" / "source" / "base"
MODULES = ["carma_precision_mod", "rad_linalg"]

EPS = np.finfo(float).eps

# The production flags (src/CARMA/Makefile, minus -march=native and -flto),
# and a bounds-checked, FP-trapping build that turns any out-of-range index,
# division by zero or overflow inside the solver into a crash.
BUILDS = {
    "production": ["-O3", "-funroll-loops"],
    "checked": ["-O0", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow"],
}

# The factors are computed in a section of a larger array, as rad_rce passes
# ``rce%lu(1:nrad,1:nrad)`` out of an (nz,nz) allocation, and the padding is
# checked afterwards to confirm nothing outside the section was written.
PROBE = textwrap.dedent("""\
    program linalg_probe
      use carma_precision_mod
      use rad_linalg
      implicit none
      integer, parameter :: npad = 3
      real(kind=f), parameter :: sentinel = 777._f
      integer :: n, nrhs, i, j, k
      logical :: ok, pad_ok
      real(kind=f), allocatable :: lu(:,:), b(:), x(:)
      integer, allocatable :: piv(:)

      open(unit=31, file='linalg_case.txt', status='old', action='read')
      open(unit=32, file='linalg_out.txt', status='replace')

      read(31,*) n, nrhs
      allocate(lu(n+npad,n+npad), b(n), x(n), piv(n+npad))

      lu(:,:) = sentinel
      piv(:)  = -7
      read(31,*) ((lu(i,j), j = 1, n), i = 1, n)

      call lu_factor(n, lu(1:n,1:n), piv(1:n), ok)

      pad_ok = all(lu(n+1:,:) == sentinel) .and. all(lu(:,n+1:) == sentinel) &
               .and. all(piv(n+1:) == -7)

      write(32,'(i2)') merge(1, 0, ok)
      write(32,'(i2)') merge(1, 0, pad_ok)
      if (ok) then
        write(32,'(i6)') (piv(i), i = 1, n)
        write(32,'(1e26.17)') ((lu(i,j), j = 1, n), i = 1, n)
      end if

      do k = 1, nrhs
        read(31,*) (b(i), i = 1, n)
        if (ok) then
          call lu_solve(n, lu(1:n,1:n), piv(1:n), b, x)
        else
          x(:) = 0._f
        end if
        write(32,'(1e26.17)') (x(i), i = 1, n)
      end do

      close(31)
      close(32)
    end program linalg_probe
""")


@pytest.fixture(scope="module", params=list(BUILDS))
def probe(request, tmp_path_factory):
    if shutil.which("gfortran") is None:
        pytest.skip("gfortran not available")

    flags = ["-ffree-line-length-512"] + BUILDS[request.param]
    build = tmp_path_factory.mktemp(f"linalg_{request.param}")
    for mod in MODULES:
        src = RT_SRC / f"{mod}.F90"
        assert src.exists(), f"missing {src}"
        subprocess.run(["gfortran", *flags, "-c", str(src)], cwd=build, check=True)

    (build / "linalg_probe.F90").write_text(PROBE)
    subprocess.run(["gfortran", *flags, "-o", "linalg_probe", "linalg_probe.F90"]
                   + [f"{m}.o" for m in MODULES],
                   cwd=build, check=True)
    return build


def _run(probe, A, rhs):
    """Factor A once and solve for every right-hand side.

    Returns ``(ok, piv, LU, X)``: ``piv`` is 1-based as in Fortran, ``LU`` the
    compact factors; both are None when ``ok`` is false.
    """
    A = np.asarray(A, dtype=float)
    rhs = np.atleast_2d(np.asarray(rhs, dtype=float))
    n = A.shape[0]

    with open(probe / "linalg_case.txt", "w") as f:
        f.write(f"{n} {rhs.shape[0]}\n")
        for row in A:
            f.write(" ".join(repr(float(v)) for v in row) + "\n")
        for b in rhs:
            f.write(" ".join(repr(float(v)) for v in b) + "\n")

    subprocess.run(["./linalg_probe"], cwd=probe, check=True)

    tok = (probe / "linalg_out.txt").read_text().split()
    ok = bool(int(tok[0]))
    assert int(tok[1]) == 1, "lu_factor wrote outside the array section it was passed"
    pos = 2

    piv = LU = None
    if ok:
        piv = np.array(tok[pos:pos + n], dtype=int)
        pos += n
        LU = np.array(tok[pos:pos + n * n], dtype=float).reshape(n, n)
        pos += n * n

    x = np.array(tok[pos:], dtype=float).reshape(rhs.shape[0], n)
    return ok, piv, LU, x


def _solve(probe, A, rhs):
    """Factor A once and solve for every right-hand side. Returns (ok, X)."""
    ok, _, _, x = _run(probe, A, rhs)
    return ok, x


def test_random_matrices_match_numpy(probe):
    """Random dense systems over a range of sizes."""
    rng = np.random.default_rng(20260813)

    for n in (1, 2, 5, 17, 64, 105):        # 105 is the production column
        A = rng.normal(size=(n, n))
        b = rng.normal(size=n)

        ok, x = _solve(probe, A, b)
        assert ok, f"n={n} reported singular"
        np.testing.assert_allclose(x[0], np.linalg.solve(A, b), rtol=1e-10, atol=1e-12)


def test_pivoting_is_actually_needed(probe):
    """A zero on the diagonal is fatal without pivoting and harmless with it."""
    A = np.array([[0.0, 1.0], [1.0, 0.0]])
    b = np.array([3.0, 7.0])

    ok, x = _solve(probe, A, b)
    assert ok, "a permutation matrix is not singular"
    np.testing.assert_allclose(x[0], np.linalg.solve(A, b), rtol=1e-12, atol=0)


def test_multiple_right_hand_sides_reuse_one_factorisation(probe):
    """lu_factor / lu_solve are split so the expensive half happens once."""
    rng = np.random.default_rng(7)
    n = 24
    A = rng.normal(size=(n, n))
    rhs = rng.normal(size=(4, n))

    ok, x = _solve(probe, A, rhs)
    assert ok
    for k in range(rhs.shape[0]):
        np.testing.assert_allclose(x[k], np.linalg.solve(A, rhs[k]),
                                   rtol=1e-10, atol=1e-12)


def test_singular_matrix_is_reported_not_silently_wrong(probe):
    """The implicit step falls back to the diagonal on `ok = false`, so a
    singular system has to be detected rather than returning noise."""
    A = np.array([[1.0, 2.0, 3.0],
                  [2.0, 4.0, 6.0],      # exactly twice row 1
                  [1.0, 0.0, 1.0]])
    ok, _ = _solve(probe, A, np.ones(3))
    assert not ok


def test_matrix_shaped_like_the_implicit_step(probe):
    """(I/dt - J) with a dense J: diagonally dominant, non-symmetric, mixed
    signs."""
    rng = np.random.default_rng(99)
    n = 105

    J = rng.normal(scale=1e-4, size=(n, n))
    J[np.diag_indices(n)] = -np.abs(rng.normal(scale=1e-2, size=n))
    J[0, 0] = +4.8e-2          # one positive diagonal entry

    A = np.eye(n) / 5000.0 - J
    b = rng.normal(scale=1e-3, size=n)

    ok, x = _solve(probe, A, b)
    assert ok
    np.testing.assert_allclose(x[0], np.linalg.solve(A, b), rtol=1e-9, atol=1e-14)


# LLM-GENERATED — UNVERIFIED (tier: simulation)
# Remove this line only after completing the checks in Assistant/POLICY.md §2.

def _apply_pivots(A, piv):
    """Apply 1-based sequential row interchanges ``piv`` to a copy of A."""
    PA = np.array(A, dtype=float)
    for k, p in enumerate(piv):
        PA[[k, p - 1]] = PA[[p - 1, k]]
    return PA


def test_factors_and_pivots_match_lapack(probe):
    """Same pivot sequence as LAPACK getrf (largest |entry|, first on ties),
    the same compact factors to rounding, and P*A = L*U."""
    rng = np.random.default_rng(314)

    # Column 1 is an exact three-way tie in |entry|; getrf keeps row 1.
    tie = np.array([[1.0, 2.0, 0.0],
                    [-1.0, 0.0, 1.0],
                    [1.0, 1.0, 1.0]])

    for A in [tie] + [rng.normal(size=(n, n)) for n in (2, 5, 17, 105)]:
        n = A.shape[0]
        ok, piv, LU, _ = _run(probe, A, np.zeros(n))
        assert ok

        lu_ref, piv_ref = scipy.linalg.lu_factor(A)
        np.testing.assert_array_equal(piv - 1, piv_ref, err_msg=f"n={n}")
        np.testing.assert_allclose(LU, lu_ref, rtol=0,
                                   atol=100 * n * EPS * np.abs(lu_ref).max())

        L = np.tril(LU, -1) + np.eye(n)
        U = np.triu(LU)
        assert np.all(np.abs(np.tril(LU, -1)) <= 1.0), "partial pivoting bounds |L| by 1"
        np.testing.assert_allclose(L @ U, _apply_pivots(A, piv), rtol=0,
                                   atol=100 * n * EPS * (np.abs(L) @ np.abs(U)).max())


def test_pivot_is_largest_entry_not_first_nonzero(probe):
    """A tiny but nonzero diagonal: pivoting only on exact zeros would take
    1e-20 as the pivot, and x[0] would come out 0 instead of 1."""
    A = np.array([[1e-20, 1.0], [1.0, 1.0]])
    b = np.array([1.0, 2.0])

    ok, piv, _, x = _run(probe, A, b)
    assert ok
    np.testing.assert_array_equal(piv, [2, 2])
    np.testing.assert_allclose(x[0], np.linalg.solve(A, b), rtol=1e-14, atol=0)


def test_singular_detected_mid_factorisation(probe):
    """A zero column stops the factorisation at that step (the ``amax == 0``
    branch), not only at the final diagonal entry."""
    rng = np.random.default_rng(5)

    for col in (0, 2):
        A = rng.normal(size=(5, 5))
        A[:, col] = 0.0
        ok, _ = _solve(probe, A, np.ones(5))
        assert not ok, f"zero column {col} not reported"

    ok, _ = _solve(probe, [[0.0]], [1.0])
    assert not ok, "1x1 zero matrix not reported"

    ok, x = _solve(probe, [[-4.0]], [2.0])
    assert ok
    np.testing.assert_allclose(x[0], [-0.5], rtol=0, atol=0)


def _backward_error(A, x, b):
    """Normwise backward error ||Ax - b|| / (||A|| ||x|| + ||b||), inf-norm."""
    return (np.abs(A @ x - b).max()
            / (np.abs(A).sum(axis=1).max() * np.abs(x).max() + np.abs(b).max()))


def test_ill_conditioned_matches_numpy_to_conditioning(probe):
    """Hilbert matrices: the solution can only agree with numpy to ~cond*eps,
    but the backward error has to be at working precision, like numpy's."""
    for n in (6, 10):
        H = 1.0 / (np.arange(n)[:, None] + np.arange(n)[None, :] + 1.0)
        b = H @ np.ones(n)
        cond = np.linalg.cond(H, p=np.inf)

        ok, x = _solve(probe, H, b)
        assert ok
        x_np = np.linalg.solve(H, b)

        assert _backward_error(H, x[0], b) < 10 * n * EPS
        assert _backward_error(H, x[0], b) < 100 * max(_backward_error(H, x_np, b), EPS)
        np.testing.assert_allclose(x[0], x_np, rtol=0, atol=10 * cond * EPS)


def test_badly_scaled_rows_and_columns(probe):
    """Rows and columns spanning sixteen decades, as the Jacobian does across
    pressure levels."""
    rng = np.random.default_rng(2718)
    n = 40

    A = rng.normal(size=(n, n)) + n * np.eye(n)
    A = (10.0 ** rng.uniform(-8, 8, size=n))[:, None] * A \
        * (10.0 ** rng.uniform(-8, 8, size=n))[None, :]
    b = rng.normal(size=n) * 10.0 ** rng.uniform(-8, 8, size=n)

    ok, x = _solve(probe, A, b)
    assert ok
    x_np = np.linalg.solve(A, b)

    assert _backward_error(A, x[0], b) < 10 * n * EPS
    assert _backward_error(A, x[0], b) < 100 * max(_backward_error(A, x_np, b), EPS)
