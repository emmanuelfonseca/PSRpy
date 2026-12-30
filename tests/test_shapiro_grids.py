"""Regression tests for the Shapiro-delay grid CLI."""

import os
from pathlib import Path
import pickle
import subprocess
import sys

import numpy as np
import pytest
from scipy.special import ndtr

from PSRpy.stats import project_shapiro_masses


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "PSRpy" / "bin" / "compute_Shapiro_pdfs.py"


def run_grid(tmp_path, n_cosi=13, third=None, m1=(1.5, 2.5), m2_lim=(0.23, 0.27),
             cosi_lim=(0.03, 0.09)):
    # Put the peaks at different fractional positions on each axis.
    m2 = np.linspace(0.23, 0.27, 13)
    cosi = np.linspace(0.03, 0.09, n_cosi)
    chi2 = ((m2[:, None] - 0.24) / 0.002)**2 + ((cosi - 0.075) / 0.005)**2
    grid = dict(PSR="synthetic", M2=m2, COSI=cosi, M2_bestfit=0.24,
                SINI_bestfit=np.sqrt(1 - 0.075**2), DOF=100, massfunc=0.003)
    if third:
        grid[third] = np.linspace(0.5, 1.5, 9)
        chi2 = chi2[:, :, None] + ((grid[third] - 1.0) / 0.1)**2
    grid["chisq"] = chi2
    with (tmp_path / "grid.pkl").open("wb") as stream:
        pickle.dump(grid, stream)

    env = dict(os.environ, MPLBACKEND="Agg", PYTHONPATH=str(ROOT) + os.pathsep +
               os.environ.get("PYTHONPATH", ""))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "grid.pkl", "-n", "25",
         "--M2", *map(str, m2_lim), "--COSI", *map(str, cosi_lim),
         "--M1", *map(str, m1)], cwd=tmp_path, env=env, check=True,
        capture_output=True, text=True,
    )
    assert "RuntimeWarning" not in result.stderr
    assert "Conversion of an array" not in result.stderr
    assert (tmp_path / "synthetic.grids.rs.png").is_file()
    with np.load(tmp_path / "gridPDFs.synthetic.rs.npz", allow_pickle=True) as data:
        assert data.files == ["grid_PDF_data"]
        saved = data["grid_PDF_data"].item()

    keys = {"PSR", "massfunc", "bestfit_SINI", "bestfit_M1", "bestfit_M2"}
    for axis in ["M1", "M2", "COSI"] + ([third] if third else []):
        keys.update((axis, "pdf_" + axis, "credible_interval_" + axis))
        pdf = saved["pdf_" + axis]
        assert saved[axis].shape == pdf.shape == (25,)
        assert pdf.sum() == pytest.approx(1)
        assert np.all(pdf >= 0)
        cdf = np.cumsum(pdf)[:-1]
        levels = [0.0228, 0.1586, 0.5, 0.8414, 0.9772]
        expected = [saved[axis][np.abs(cdf - q).argmin()] for q in levels]
        np.testing.assert_array_equal(saved["credible_interval_" + axis], expected)
        if third and axis != third:
            keys.add("pdf2D_" + third + axis)
    for plane in ("pdf2D_M2COSI", "pdf2D_M2M1", "pdf2D_M1COSI"):
        keys.add(plane)
        assert saved[plane].shape == (25, 25)
        assert saved[plane].max() == pytest.approx(0.5)
        assert saved[plane].min() >= 0
    assert set(saved) == keys
    assert all(np.isfinite(saved[k]).all() for k in keys - {"PSR"})
    assert tv(saved["pdf2D_M2M1"].sum(axis=0), saved["pdf_M1"]) < 1e-14
    assert tv(saved["pdf2D_M1COSI"].sum(axis=1), saved["pdf_M1"]) < 1e-14
    return saved, result.stdout


def tv(a, b):
    return np.abs(a / a.sum() - b / b.sum()).sum() / 2


@pytest.mark.parametrize("n_cosi", [13, 17], ids=["square", "rectangular"])
def test_m2_cosi_axis_order(tmp_path, n_cosi):
    data, _ = run_grid(tmp_path, n_cosi)
    assert tv(data["pdf2D_M2M1"].sum(axis=1), data["pdf_M2"]) < 1e-14
    assert tv(data["pdf2D_M1COSI"].sum(axis=0), data["pdf_COSI"]) < 1e-14
    plane = data["pdf2D_M2COSI"]
    assert np.unravel_index(plane.argmax(), plane.shape) == (6, 18)
    assert not plane[[0, -1], :].any()
    assert not plane[:, [0, -1]].any()
    assert data["M2"] @ data["pdf_M2"] == pytest.approx(0.24, abs=1e-5)
    assert data["COSI"] @ data["pdf_COSI"] == pytest.approx(0.075, abs=0.0001)


@pytest.mark.parametrize("third", ["PX", "DIST"])
def test_third_axis_order(tmp_path, third):
    data, _ = run_grid(tmp_path, n_cosi=17, third=third)
    for axis, peak in (("M2", 6), ("COSI", 18), ("M1", 10)):
        plane = data["pdf2D_" + third + axis]
        assert plane.shape == (25, 25)
        assert np.isfinite(plane).all()
        assert plane.sum() == pytest.approx(1)
        row, column = np.unravel_index(plane.argmax(), plane.shape)
        assert row == 12
        assert column == peak
        np.testing.assert_allclose(plane.sum(axis=1), data["pdf_" + third], atol=1e-15)


def test_cli_cropped_window(tmp_path):
    data, stdout = run_grid(tmp_path, m1=(1.88, 1.90))
    _, _, excluded = project_shapiro_masses(
        data["M1"], data["M2"], data["COSI"], data["massfunc"], data["pdf2D_M2COSI"]
    )
    assert 0 < excluded < 1
    assert f"WARNING: --M1 bin edges exclude {excluded:.12g}" in stdout
    assert tv(data["pdf2D_M2COSI"].sum(axis=1), data["pdf_M2"]) < 1e-14
    assert tv(data["pdf2D_M2COSI"].sum(axis=0), data["pdf_COSI"]) < 1e-14


def test_cli_empty_window(tmp_path):
    with pytest.raises(subprocess.CalledProcessError) as exc:
        run_grid(tmp_path, m1=(5, 6))
    assert "No finite probability in the selected M1 range" in exc.value.stderr
    assert "RuntimeWarning" not in exc.value.stderr
    assert not list(tmp_path.glob("*.npz"))


def test_cli_zero_m2_and_invalid_cosi(tmp_path):
    data, _ = run_grid(tmp_path, m2_lim=(0.0, 0.27), cosi_lim=(0.0, 0.09))
    assert data["M2"][0] == 0.0
    assert data["COSI"][0] == 0.0
    assert tv(data["pdf2D_M2M1"].sum(axis=1), data["pdf_M2"]) < 1e-14
    assert tv(data["pdf2D_M1COSI"].sum(axis=0), data["pdf_COSI"]) < 1e-14

    bad_dir = tmp_path / "bad_cosi"
    bad_dir.mkdir()
    with pytest.raises(subprocess.CalledProcessError) as exc:
        run_grid(bad_dir, cosi_lim=(0.0, 1.01))
    assert "cosi must be in [-1, 1]" in exc.value.stderr
    assert "Traceback" not in exc.value.stderr


def test_cli_px_cropped_exclusion_weighted(tmp_path):
    # Unequal slice weights ensure the reported PX exclusion is slice-weighted.
    m2 = np.linspace(0.23, 0.27, 13)
    cosi = np.linspace(0.03, 0.09, 13)
    px = np.linspace(0.5, 1.5, 5)
    # Shift peak M2 across PX slices so different slices have different M1 crops.
    chi2 = np.stack([
        ((m2[:, None] - (0.236 + 0.004 * k)) / 0.003)**2
        + ((cosi - 0.075) / 0.006)**2 + ((px[k] - 0.75) / 0.15)**2
        for k in range(len(px))
    ], axis=2)
    grid = dict(PSR="synthetic", M2=m2, COSI=cosi, PX=px, M2_bestfit=0.24,
                SINI_bestfit=np.sqrt(1 - 0.075**2), DOF=100, massfunc=0.003,
                chisq=chi2)
    with (tmp_path / "grid.pkl").open("wb") as stream:
        pickle.dump(grid, stream)
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONPATH=str(ROOT) + os.pathsep +
               os.environ.get("PYTHONPATH", ""))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "grid.pkl", "-n", "25",
         "--M2", "0.23", "0.27", "--COSI", "0.03", "0.09",
         "--M1", "1.82", "1.95"], cwd=tmp_path, env=env, check=True,
        capture_output=True, text=True,
    )
    pdf3d = np.exp(-0.5 * (chi2 - chi2.min()))
    px_weights = pdf3d.sum(axis=(0, 1))
    px_weights /= px_weights.sum()
    m1_1d = np.linspace(1.82, 1.95, len(m2))
    expected_excluded = sum(
        px_weights[k] * project_shapiro_masses(m1_1d, m2, cosi, 0.003, pdf3d[:, :, k])[2]
        for k in range(len(px))
    )
    unweighted = np.mean([
        project_shapiro_masses(m1_1d, m2, cosi, 0.003, pdf3d[:, :, k])[2]
        for k in range(len(px))
    ])
    assert abs(expected_excluded - unweighted) > 0.02
    assert (f"WARNING: --M1 bin edges exclude {expected_excluded:.12g} of the "
            "probability on the original PX/DIST grid.") in result.stdout


def test_float_adjacent_bins_nonnegative():
    x0 = 1.5
    m1 = np.array([x0, np.nextafter(x0, 2.0), np.nextafter(np.nextafter(x0, 2.0), 2.0)])
    m2 = np.array([0.0, 0.25, 0.5])
    cosi = np.array([0.0, 0.05, 0.1])
    p = np.ones((3, 3), dtype=float)
    a, b, excluded = project_shapiro_masses(m1, m2, cosi, 0.003, p)
    assert np.all(a >= 0) and np.all(b >= 0)
    assert 0.0 <= excluded <= 1.0


def check_marginals(a, b, retained):
    assert a.shape == (retained.shape[0], b.shape[0])
    assert b.shape[1] == retained.shape[1]
    for plane in (a, b):
        assert np.all(np.isfinite(plane) & (plane >= 0))
        assert plane.sum() == pytest.approx(retained.sum(), rel=1e-14)
    assert tv(a.sum(axis=0), b.sum(axis=1)) < 1e-14
    assert tv(a.sum(axis=1), retained.sum(axis=1)) < 1e-14
    assert tv(b.sum(axis=0), retained.sum(axis=0)) < 1e-14


@pytest.mark.parametrize("case", ["narrow", "broad", "undersampled"])
def test_correlated_gaussian_marginals_and_support(case):
    m1 = np.linspace(1.7, 2.5, 128)
    m2 = np.linspace(0.23, 0.28, 128)
    cosi = np.linspace(0.03, 0.06, 128)
    sigma, mean_c, sigma_c = 0.006, 0.045, 0.004
    if case != "narrow":
        m1 = np.linspace(1.25, 2.5, 128)
        cosi = np.linspace(0.01, 0.50, 128)
        mean_c, sigma_c = 0.21, 0.085
    if case == "undersampled":
        m1 = np.linspace(1.50, 2.19, 128)
        m2 = np.linspace(0.245, 0.26, 128)
        sigma, mean_c, sigma_c = 0.003, 0.4, 0.05
    u = (m2[:, None] - 0.253) / sigma
    v = (cosi - mean_c) / sigma_c
    p = np.exp(-0.5 * (u**2 + (v - 0.5*u)**2 / 0.75))
    p[[0, -1], :] = p[:, [0, -1]] = 0
    a, b, excluded = project_shapiro_masses(m1, m2, cosi, 0.0029733870497932564, p)
    assert excluded == 0
    check_marginals(a, b, p)
    for slices in (a, b.T):
        for row in slices:
            support = np.flatnonzero(row > 1e-12 * row.max())
            assert np.all(np.diff(support) == 1)


def test_gaussian_quadrature():
    # Independent reference for a continuous Gaussian. Integrate over cos i
    # by Gauss-Legendre and up to each inverse M2 edge by the normal CDF.
    f = 0.003
    m1 = np.linspace(1, 3, 121)
    m2 = np.linspace(0.21, 0.30, 401)
    cosi = np.linspace(0, 0.5, 301)
    weights = np.exp(-0.5 * (((m2[:, None] - 0.253) / 0.006)**2
                             + ((cosi - 0.25) / 0.04)**2))
    a, b, excluded = project_shapiro_masses(m1, m2, cosi, f, weights)
    assert excluded == 0
    nodes, coeff = np.polynomial.legendre.leggauss(128)
    c = (nodes + 1) / 4
    coeff *= np.exp(-0.5 * ((c - 0.25) / 0.04)**2)
    edges = np.linspace(1 - 1/120, 3 + 1/120, 122)
    lo, hi = 0.1, 0.5
    for _ in range(50):
        y = (lo + hi) / 2
        mass = np.sqrt((y * np.sqrt(1 - c[:, None]**2))**3 / f) - y
        lo, hi = np.where(mass < edges, y, lo), np.where(mass < edges, hi, y)
    expected = np.diff(coeff @ ndtr((lo - 0.253) / 0.006))
    assert tv(a.sum(axis=0), expected) < 1e-4
    assert tv(b.sum(axis=1), expected) < 1e-4


def test_poles_equator_and_symmetry():
    p = np.array([[1, 0, 2, 0, 1], [2, 3, 4, 3, 2]], dtype=float)
    with np.errstate(all="raise"):
        a, b, excluded = project_shapiro_masses(
            np.linspace(-2, 2, 61), [0.1, 0.6], [-1, -0.5, 0, 0.5, 1], 0.2, p
        )
    assert excluded == 0
    check_marginals(a, b, p)
    np.testing.assert_array_equal(b, b[:, ::-1])


def test_turning_point_and_cropped_bins():
    # At c=0 and f=27/16 the first M2 cell [0, 27/16] maps from 0
    # down to -1/4 at M2=3/4 and back to 0. The COSI span rounds to zero.
    p = np.array([[4, 0], [0, 0]])
    args = ([27/32, 81/32], [0, 1e-10], 27/16, p)
    a, b, excluded = project_shapiro_masses([-3/16, -1/16], *args)
    assert excluded == 0
    np.testing.assert_allclose(a[0], [2, 2])
    check_marginals(a, b, p)
    a, b, excluded = project_shapiro_masses([-5/32, -3/32], *args)
    assert excluded == pytest.approx(0.5)
    np.testing.assert_allclose(a[0], [1, 1])
    check_marginals(a, b, p / 2)


@pytest.mark.parametrize("centers, bin_index", [([-1, 1], 1), ([1, 3], 0), ([-3, -1], 1)])
def test_point_mass_edge_ties(centers, bin_index):
    # The middle cell has both edges rounded to 1. Its M1 is exactly zero.
    m2 = [np.nextafter(1., 0.), 1., np.nextafter(1., 2.)]
    p = np.array([[0, 0], [3, 0], [0, 0]])
    a, b, excluded = project_shapiro_masses(centers, m2, [0, 1e-10], 1, p)
    assert excluded == 0
    assert a[1, bin_index] == b[bin_index, 0] == 3
    check_marginals(a, b, p)


def test_equator_crossing_trapezoid():
    # At M2=1, c in [-1/4, 1/4], the two endpoints have equal mass.
    # The maximum is at c=0. The first bin covers the entire rising ramp
    # and the next bin an equal width of the flat part of the trapezoid.
    low = -4 / 27
    r = 2 * (np.sqrt(2) - 1) - low
    s = 1 - (1 - 0.25**2)**0.75
    p = np.array([[0, 1, 0], [0, 0, 0]])
    a, b, excluded = project_shapiro_masses(
        [low - s/2, low + s/2], [1, 3], [-0.5, 0, 0.5], 1, p
    )
    np.testing.assert_allclose(a[0], [s / (2*r), s / r], rtol=1e-14)
    np.testing.assert_array_equal(a[0], b[:, 1])
    assert excluded == pytest.approx(1 - 1.5*s/r, abs=1e-15)


def test_single_and_full_columns_and_true_gaps():
    p = np.eye(5)
    p[:, 1] = 1
    p[:, 2] = [1, 0, 0, 0, 1]
    a, b, excluded = project_shapiro_masses(
        np.linspace(0.5, 12.5, 5), np.arange(1., 6.), np.linspace(0.01, 0.02, 5), 0.4, p
    )
    assert a.sum() == pytest.approx(p.sum() * (1 - excluded))
    assert np.count_nonzero(b[:, 0]) == 1
    assert np.all(b[:, 1] > 0)
    assert b[2, 2] == 0
    assert b[0, 2] > 0 and b[-1, 2] > 0


@pytest.mark.parametrize("empty", [True, False])
def test_no_retained_mass(empty):
    p = np.zeros((2, 3)) if empty else np.ones((2, 3))
    a, b, excluded = project_shapiro_masses([10, 11], [0.2, 0.3], [-1, 0, 1], 0.01, p)
    assert not a.any() and not b.any()
    assert excluded == (0 if empty else 1)


def test_rectangular_slice_linearity_with_crop():
    axes = ([0.5, 1, 1.2, 2, 2.1], [0.12, 0.23, 0.34], [-1, -0.1, 0.2, 0.8], 0.003)
    cube = np.random.default_rng(42).random((3, 4, 6))
    a, b, excluded = project_shapiro_masses(*axes, cube.sum(axis=2))
    assert a.shape == (3, 5) and b.shape == (5, 4)
    assert 0 < excluded < 1
    parts = [project_shapiro_masses(*axes, p) for p in np.moveaxis(cube, 2, 0)]
    np.testing.assert_allclose(a, sum(part[0] for part in parts), atol=1e-15)
    np.testing.assert_allclose(b, sum(part[1] for part in parts), atol=1e-15)
    assert tv(a.sum(axis=0), b.sum(axis=1)) < 1e-14
    assert excluded == pytest.approx(1 - a.sum() / cube.sum(), abs=1e-15)
    assert excluded == pytest.approx(np.average([part[2] for part in parts],
                                                weights=cube.sum(axis=(0, 1))))


@pytest.mark.parametrize("name, value", [
    ("m1", [0]), ("m1", [1, 1]), ("m1", [1, np.inf]), ("m1", [[1, 2]]),
    ("m2", [2, 1]), ("m2", [-1, 1]), ("m2", [1, np.nan]),
    ("cosi", [-1.1, 0]), ("cosi", [0, 1.1]), ("cosi", [0, 0]),
    ("mass_function", 0), ("mass_function", -1), ("mass_function", np.nan),
    ("mass_function", [1]), ("weights", np.ones((2, 3))), ("weights", -np.ones((2, 2))),
    ("weights", np.full((2, 2), np.nan)), ("weights", np.full((2, 2), np.inf)),
])
def test_invalid_input(name, value):
    kwargs = dict(m1=[0, 1], m2=[1, 2], cosi=[0, 1], mass_function=1, weights=np.ones((2, 2)))
    kwargs[name] = value
    with pytest.raises(ValueError, match=name):
        project_shapiro_masses(**kwargs)
