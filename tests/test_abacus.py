"""ABACUS parser and conductivity regressions."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

import main as cli
from quantum_macaroni import (
    AbacusParser,
    BoltzmannTransportCalculator,
    SKWInterpolator,
    calculate_spin_polarized_transport,
)
from quantum_macaroni.core.constants import BOHR_TO_ANG, KB_EV

LATTICE = np.array([[0.0, 2.0, 2.0], [2.0, 0.0, 2.0], [2.0, 2.0, 0.0]])
KPOINTS = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5], [0.5, 0.5, 0.0]])
MESH = (6, 6, 6)
LOG = """ABACUS
Atomic-orbital Based Ab-initio Computation at UStc
Lattice constant (Bohr) = 2
TOTAL ATOM NUMBER = 1
DIRECT COORDINATES
atom x y z mag
Al 0.0 0.0 0.0 0.0
Lattice vectors: (Cartesian coordinate: in unit of a_0)
0 2 2
2 0 2
2 2 0
Number of electronic states (NBANDS) = 2
SPACE GROUP OPERATIONS = 48
nspin = {nspin}
nkstot = 8
K-POINTS REDUCTION ACCORDING TO SYMMETRY
IBZ DIRECT_X DIRECT_Y DIRECT_Z WEIGHT ibz2bz
1 0.0 0.0 0.0 0.1250 0
2 0.5 0.5 0.5 0.5000 1
3 0.5 0.5 0.0 0.3750 2

#FERMI ENERGY# 1.0 eV
"""
DOS = """0 # ionic step
3 # number of points
# energy(eV) dos dos_int dos_smear(1/eV) dos_smear_int
0 1.0 1.0 0.2 0.2
1 0.0 1.0 0.6 0.8
2 1.0 2.0 0.2 1.0
"""


def _output(directory: Path, nspin: int) -> Path:
    """Write a small fcc calculation with known fractional coordinates and energies."""
    log = directory / "running_nscf.log"
    log.write_text(LOG.format(nspin=nspin))
    coordinates = KPOINTS @ np.linalg.inv(LATTICE.T)
    data = ["1 # ionic step", "Electronic state energy (eV) and occupations"]
    for spin in range(1, nspin + 1):
        data.append(f"Spin number {spin}")
        for index, (cartesian, energy) in enumerate(zip(coordinates, (0.0, 1.2, 1.6), strict=True), start=1):
            data.extend(
                [
                    f"spin={spin} k-point={index}/3 Cartesian={' '.join(map(str, cartesian))}",
                    f"1 {energy} 0.5",
                    "2 4.0 0.0",
                ]
            )
    (directory / "eig_occ.txt").write_text("\n".join(data) + "\n")
    return log


@pytest.mark.parametrize("nspin", [1, 2])
def test_abacus_conductivity_modes(tmp_path: Path, nspin: int) -> None:
    """Compute the same conductivity through scans and the single-state calculator."""
    path = _output(tmp_path, nspin)
    bands = AbacusParser().parse(path)
    assert bands.eigenvalues.shape == (nspin, 3, 2)
    assert bands.symops.shape == (48, 3, 3)
    np.testing.assert_array_equal(bands.kpoints, KPOINTS)
    np.testing.assert_allclose(bands.lattice, LATTICE * (2 * BOHR_TO_ANG))
    np.testing.assert_array_equal(bands.eigenvalues[:, :, 0], np.tile([0.0, 1.2, 1.6], (nspin, 1)))

    interpolator = SKWInterpolator(bands.kpoints, bands.eigenvalues, bands.lattice, bands.symops, lr_ratio=4)
    direct = BoltzmannTransportCalculator(interpolator).calculate_conductivity(bands.fermi_energy, 300.0, MESH)
    temperatures = calculate_spin_polarized_transport(
        path, parser="abacus", temperature=[300, 450], kpoint_mesh=MESH, lr_ratio=4
    )
    shifts = calculate_spin_polarized_transport(
        path, parser="abacus", temperature=[300, 450], chemical_potential=[-0.1, 0.0], kpoint_mesh=MESH, lr_ratio=4
    )
    assert np.isfinite(direct).all()
    assert np.trace(direct) > 0.0
    np.testing.assert_allclose(temperatures["sigma"][0], direct, rtol=1e-8, atol=1e-7)
    # A chemical-potential sweep uses a wider energy grid with slightly different bin edges.
    at_fermi_level = next(scan for shift, scan in shifts.items() if shift == 0.0)
    np.testing.assert_allclose(at_fermi_level[300.0]["sigma"], direct, rtol=1e-6, atol=1e-7)


def test_abacus_cli_dos_and_checkpoint(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Attach DOS to the same conductivity and invalidate cached results when bands change."""
    path = _output(tmp_path, 1)
    checkpoint = tmp_path / "state.npz"
    output = tmp_path / "transport.json"
    dos = tmp_path / "dos.txt"
    dos.write_text(DOS)
    argv = ["main.py", str(path), "--checkpoint", str(checkpoint), "--output", str(output), "--kmesh", "6", "6", "6"]
    monkeypatch.setattr(sys, "argv", argv)
    cli.main()
    band_only = json.loads(output.read_text())
    assert band_only["meta"]["parser"] == "abacus"
    capsys.readouterr()

    monkeypatch.setattr(sys, "argv", [*argv, "--dos-file", str(dos)])
    cli.main()
    combined = json.loads(output.read_text())
    assert combined["0.0"] == band_only["0.0"]
    assert combined["dos"]["energies"] == [-1.0, 0.0, 1.0]
    assert combined["dos"]["dos"] == [[[0.2], [0.6], [0.2]]]
    assert "Loaded completed transport result" in capsys.readouterr().out

    eigenvalues = tmp_path / "eig_occ.txt"
    eigenvalues.write_text(eigenvalues.read_text().replace("1 1.2 0.5", "1 1.3 0.5"))
    cli.main()
    updated = json.loads(output.read_text())
    assert updated["0.0"]["300.0"]["sigma_avg"] != combined["0.0"]["300.0"]["sigma_avg"]
    assert "Loaded completed transport result" not in capsys.readouterr().out


def test_abacus_rejects_mismatched_kpoints(tmp_path: Path) -> None:
    """Reject a log and eigenvalue file from different k-point grids."""
    path = _output(tmp_path, 1)
    path.write_text(path.read_text().replace("2 0.5 0.5 0.5", "2 0.4 0.4 0.4"))
    with pytest.raises(ValueError, match="K-point coordinates differ"):
        AbacusParser().parse(path)


@pytest.mark.parametrize("jspins", [1, 2])
def test_abacus_seebeck_from_dos(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, jspins: int) -> None:
    """Estimate Seebeck in V/K using DOS files alone, including paired spin output."""
    header = "0 # ionic step\n3 # number of points\n# energy(eV) dos dos_int dos_smear(1/eV) dos_smear_int\n"
    dos_path = tmp_path / ("dos.txt" if jspins == 1 else "doss1.txt")
    dos_path.write_text(header + "0.9 0 0 1 0\n1.0 0 0 2 0\n1.1 0 0 3 0\n")
    if jspins == 2:  # noqa: PLR2004
        (tmp_path / "doss2.txt").write_text(header + "0.9 0 0 4 0\n1.0 0 0 2 0\n1.1 0 0 1 0\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "main.py",
            str(dos_path),
            "--seebeck-from-dos",
            "--fermi-energy",
            "1.0",
            "--temperature",
            "300",
            "500",
            "3",
            "--chemical-potential",
            "-0.1",
            "0.1",
            "3",
        ],
    )
    cli.main()
    result = json.loads((tmp_path / "seebeck_dos_results.json").read_text())
    assert result["meta"]["jspins"] == jspins
    assert result["meta"]["units"]["seebeck_avg"] == "V/K"
    assert result.keys() == {"-0.1", "0.0", "0.1", "meta"}
    assert result["0.0"].keys() == {"300.0", "400.0", "500.0"}
    left, center, right = (1, 2, 3) if jspins == 1 else (5, 4, 4)
    edge = 0.25 / np.cosh(0.1 / (2 * KB_EV * 300)) ** 2
    expected = -0.1 * (right - left) * edge / (300 * (0.5 * center + (left + right) * edge))
    assert result["0.0"]["300.0"]["seebeck_avg"] == pytest.approx(expected)
    assert not (tmp_path / "transport_state.npz").exists()
