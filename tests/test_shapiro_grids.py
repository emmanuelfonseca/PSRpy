"""Regression tests for the Shapiro-delay grid CLI."""

import os
from pathlib import Path
import pickle
import subprocess
import sys

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "PSRpy" / "bin" / "compute_Shapiro_pdfs.py"


def run_grid(tmp_path, n_cosi=13, third=None, m1=(1.5, 2.5)):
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
         "--M2", "0.23", "0.27", "--COSI", "0.03", "0.09",
         "--M1", *map(str, m1)], cwd=tmp_path, env=env, check=True,
        stdout=subprocess.PIPE, text=True,
    )
    assert (tmp_path / "synthetic.grids.rs.png").is_file()
    with np.load(tmp_path / "gridPDFs.synthetic.rs.npz", allow_pickle=True) as data:
        assert data.files == ["grid_PDF_data"]
        return data["grid_PDF_data"].item(), result.stdout


@pytest.mark.parametrize("n_cosi", [13, 17], ids=["square", "rectangular"])
def test_m2_cosi_axis_order(tmp_path, n_cosi):
    data, _ = run_grid(tmp_path, n_cosi)
    plane = data["pdf2D_M2COSI"]
    assert np.unravel_index(plane.argmax(), plane.shape) == (6, 18)
    assert not plane[[0, -1], :].any()
    assert not plane[:, [0, -1]].any()
    assert data["M2"] @ data["pdf_M2"] == pytest.approx(0.24, abs=1e-5)
    assert data["COSI"] @ data["pdf_COSI"] == pytest.approx(0.075, abs=0.0001)


def test_px_axis_order(tmp_path):
    data, _ = run_grid(tmp_path, third="PX")
    for axis, peak in (("M2", 6), ("COSI", 18), ("M1", None)):
        plane = data["pdf2D_PX" + axis]
        assert plane.shape == (25, 25)
        assert np.isfinite(plane).all()
        assert plane.sum() == pytest.approx(1)
        row, column = np.unravel_index(plane.argmax(), plane.shape)
        assert row == 12
        if peak is not None:
            assert column == peak
