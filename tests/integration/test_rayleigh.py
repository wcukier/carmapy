"""``rad_rayleigh``'s cross-sections against pyHARP's ``Rayleigh`` opacity.

Skipped unless ``gfortran`` and a pyHARP with ``pyharp.opacity.Rayleigh``
(2.8 or later) are available.
"""
import shutil
import subprocess
import textwrap
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.fortran_probe

REPO_ROOT = Path(__file__).parent.parent.parent
RT_SRC = REPO_ROOT / "src" / "CARMA" / "source" / "base"
MODULES = ["carma_precision_mod", "rad_rayleigh"]

# The species and opacity pyHARP needs to build its Rayleigh module.
PYHARP_CONFIG = textwrap.dedent("""\
    species:
      - name: H2
        composition: {H: 2}
      - name: He
        composition: {He: 1}

    geometry:
      cells:
        nx1: 1

    opacities:
      rayleigh:
        type: rayleigh
        species: [H2, He]
        nmom: 2

    bands:
      - name: shortwave
        range: [1000.0, 40000.0]
        opacities: [rayleigh]
        solver: disort
        nwave: 1
        nstr: 4
        flags: lamber,quiet,onlyfl
""")

# Wavenumbers [cm^-1] across the Sonora bands, 0.268 to 5 um.
WAVENUMBERS = [37313.4, 25000.0, 20000.0, 14285.7, 10000.0, 5000.0, 2000.0]

# (x_H2, x_He) number fractions; the first is the solar mix rad_rce uses.
MIXTURES = [(0.86, 0.14), (1.0, 0.0), (0.0, 1.0), (0.5, 0.5)]

PROBE = textwrap.dedent("""\
    program rayleigh_probe
      use carma_precision_mod
      use rad_rayleigh
      implicit none
      integer :: ncase, i
      real(kind=f) :: wn, xh2, xhe
      real(kind=f) :: x(RAY_NSPEC)

      open(unit=31, file='ray_case.txt', status='old', action='read')
      open(unit=32, file='ray_out.txt', status='replace')

      read(31,*) ncase
      do i = 1, ncase
        read(31,*) wn, xh2, xhe
        x(RAY_H2) = xh2
        x(RAY_HE) = xhe
        ! Wavelength from wavenumber, as rad_rce does.
        write(32,'(3e26.17)') ray_sigma(RAY_H2, 1._f / wn), &
                              ray_sigma(RAY_HE, 1._f / wn), &
                              ray_sigma_mix(x, 1._f / wn)
      end do

      close(31)
      close(32)
    end program rayleigh_probe
""")


@pytest.fixture(scope="module")
def probe(tmp_path_factory):
    if shutil.which("gfortran") is None:
        pytest.skip("gfortran not available")

    build = tmp_path_factory.mktemp("rayleigh")
    for mod in MODULES:
        src = RT_SRC / f"{mod}.F90"
        assert src.exists(), f"missing {src}"
        subprocess.run(["gfortran", "-ffree-line-length-512", "-O2", "-c", str(src)],
                       cwd=build, check=True)

    (build / "rayleigh_probe.F90").write_text(PROBE)
    subprocess.run(["gfortran", "-ffree-line-length-512", "-O2", "-o", "rayleigh_probe",
                    "rayleigh_probe.F90"] + [f"{m}.o" for m in MODULES],
                   cwd=build, check=True)
    return build


@pytest.fixture(scope="module")
def pyharp_rayleigh(tmp_path_factory):
    """pyHARP's Rayleigh cross-section [cm^2/molecule] of a mixture, as a
    function of (wavenumbers, x_H2, x_He)."""
    torch = pytest.importorskip("torch", reason="pyharp extra not installed")
    pyharp = pytest.importorskip("pyharp", reason="pyharp extra not installed")
    opacity = pytest.importorskip("pyharp.opacity")
    if not hasattr(opacity, "Rayleigh"):
        pytest.skip("this pyHARP has no Rayleigh opacity (needs 2.8 or later)")
    from pyharp import constants

    cfg = tmp_path_factory.mktemp("pyharp_rayleigh") / "rayleigh.yaml"
    cfg.write_text(PYHARP_CONFIG)
    band = pyharp.RadiationOptions.from_yaml(str(cfg)).bands()[0]
    module = opacity.Rayleigh(band.opacities()["rayleigh"])

    def sigma(wavenumbers, x_h2, x_he):
        # Concentration in mol/m^3: extinction [1/m] is then the cross-section
        # in m^2/mol.
        conc = torch.tensor([[[x_h2, x_he]]], dtype=torch.float64)
        wn = torch.tensor(wavenumbers, dtype=torch.float64)
        ext = module.forward(conc, {"wavenumber": wn})[:, 0, 0, 0].numpy()
        return ext / (constants.Avogadro * 1.0e-4)

    return sigma


def _sigma(probe, cases):
    """cases: list of (wavenumber_cm-1, x_H2, x_He). Returns (n, 3) of
    [sigma_H2, sigma_He, sigma_mix] in cm^2/molecule."""
    with open(probe / "ray_case.txt", "w") as f:
        f.write(f"{len(cases)}\n")
        for wn, xh2, xhe in cases:
            f.write(f"{wn!r} {xh2!r} {xhe!r}\n")

    subprocess.run(["./rayleigh_probe"], cwd=probe, check=True)

    tok = (probe / "ray_out.txt").read_text().split()
    return np.array([float(v) for v in tok], dtype=float).reshape(len(cases), 3)


@pytest.mark.parametrize("x_h2,x_he", MIXTURES)
def test_matches_pyharp(probe, pyharp_rayleigh, x_h2, x_he):
    """Mixture cross-section equals pyHARP's, across the Sonora bands."""
    got = _sigma(probe, [(wn, x_h2, x_he) for wn in WAVENUMBERS])[:, 2]
    ref = pyharp_rayleigh(WAVENUMBERS, x_h2, x_he)

    np.testing.assert_allclose(got, ref, rtol=1e-12, atol=0.0)


def test_species_match_pyharp(probe, pyharp_rayleigh):
    """Each species alone equals pyHARP's."""
    got = _sigma(probe, [(wn, 1.0, 0.0) for wn in WAVENUMBERS])

    np.testing.assert_allclose(got[:, 0], pyharp_rayleigh(WAVENUMBERS, 1.0, 0.0),
                               rtol=1e-12, atol=0.0)
    np.testing.assert_allclose(got[:, 1], pyharp_rayleigh(WAVENUMBERS, 0.0, 1.0),
                               rtol=1e-12, atol=0.0)


def test_degenerate_inputs_return_zero(probe):
    """A non-positive wavelength returns zero."""
    got = _sigma(probe, [(-1.0, 1.0, 0.0)])[0]
    assert np.all(got == 0.0)
