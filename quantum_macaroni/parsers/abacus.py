"""Read ABACUS SCF and NSCF electronic-structure output for transport."""

import re
from itertools import takewhile
from pathlib import Path

import numpy as np
import numpy.typing as npt
from scipy.spatial import KDTree

from quantum_macaroni.core.constants import BOHR_TO_ANG
from quantum_macaroni.core.symmetry import lattice_rotations, point_group
from quantum_macaroni.parsers.base import DOSResult, ParserResult

_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
_VECTOR = rf"({_NUMBER})[ \t]+({_NUMBER})[ \t]+({_NUMBER})"
_KPOINT = re.compile(rf"^[ \t]*spin=(\d+)\s+k-point=(\d+)/(\d+)\s+Cartesian=\s*{_VECTOR}.*$", re.MULTILINE)
_ENERGY_ROW = re.compile(rf"^\s*(\d+)\s+({_NUMBER})\s+{_NUMBER}\s*$")
_IONIC_STEP = re.compile(r"^[ \t]*\d+[ \t]+# ionic step[ \t]*$", re.MULTILINE)
_EIGENVALUES = "eig_occ.txt"
_LOG_NAMES = ("running_scf.log", "running_nscf.log")
_COORD_TOL = 2e-6
_LOG_KPOINT_TOL = 1e-5
_DIMENSIONS = 3


def _float(value: str) -> float:
    """Convert a printed number, including a Fortran exponent."""
    return float(value.lower().replace("d", "e"))


def _log_field(log: str, label: str, pattern: str = _NUMBER) -> str:
    """Read a required scalar field from the run log."""
    match = re.search(rf"^[ \t]*{re.escape(label)}[ \t]*=[ \t]*({pattern})\b", log, re.MULTILINE)
    if match is None:
        raise ValueError(f"Missing {label} in ABACUS run log")
    return match[1]


def _lattice(log: str) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Return the lattice in angstrom and in ABACUS lattice-constant units."""
    match = re.search(rf"^\s*Lattice vectors:.*\n[ \t]*{_VECTOR}\n[ \t]*{_VECTOR}\n[ \t]*{_VECTOR}", log, re.MULTILINE)
    if match is None:
        raise ValueError("Missing lattice vectors in ABACUS run log")
    reduced = np.array([_float(token) for token in match.groups()]).reshape(3, 3)
    scale = _float(_log_field(log, "Lattice constant (Bohr)")) * BOHR_TO_ANG
    lattice = reduced * scale
    if scale <= 0.0 or not np.isfinite(lattice).all() or np.linalg.matrix_rank(lattice) < _DIMENSIONS:
        raise ValueError("Invalid lattice in ABACUS run log")
    return lattice, reduced


def _fermi_energy(log: str) -> float:
    """Read the final common Fermi level in eV."""
    levels = re.findall(rf"^[ \t]*#FERMI ENERGY#[ \t]+({_NUMBER})[ \t]+eV\b", log, re.MULTILINE)
    if not levels:
        # The energy table labels the two columns Rydberg and eV, respectively.
        levels = re.findall(rf"^[ \t]*E_Fermi[ \t]+{_NUMBER}[ \t]+({_NUMBER})[ \t]*$", log, re.MULTILINE)
    if not levels or not np.isfinite(fermi := _float(levels[-1])):
        raise ValueError("ABACUS run log must contain a finite, common Fermi energy in eV")
    return fermi


def _band_data(path: Path, nspin: int, nbands: int) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Read complete spin/k-point blocks and the energies in eV."""
    content = path.read_text(encoding="utf-8")
    if len(_IONIC_STEP.findall(content)) != 1:
        raise ValueError("ABACUS transport requires eig_occ.txt from a single ionic step")
    blocks = list(_KPOINT.finditer(content))
    if not blocks:
        raise ValueError("No k-point blocks in ABACUS eig_occ.txt")
    nk = int(blocks[0][3])
    if nk <= 0 or len(blocks) != nspin * nk:
        raise ValueError("Incomplete spin or k-point blocks in ABACUS eig_occ.txt")
    coordinates = np.empty((nspin, nk, 3), dtype=np.float64)
    eigenvalues = np.empty((nspin, nk, nbands), dtype=np.float64)
    seen = set()
    for block, following in zip(blocks, [*blocks[1:], None], strict=True):
        spin, index = int(block[1]), int(block[2])
        if not (1 <= spin <= nspin and 1 <= index <= nk and int(block[3]) == nk) or (spin, index) in seen:
            raise ValueError("Inconsistent spin or k-point indices in ABACUS eig_occ.txt")
        seen.add((spin, index))
        coordinates[spin - 1, index - 1] = [_float(value) for value in block.groups()[3:]]
        end = following.start() if following else len(content)
        rows = [match for line in content[block.end() : end].splitlines() if (match := _ENERGY_ROW.fullmatch(line))]
        if [int(row[1]) for row in rows] != list(range(1, nbands + 1)):
            raise ValueError(f"Incomplete band indices at spin {spin}, k-point {index} in ABACUS eig_occ.txt")
        eigenvalues[spin - 1, index - 1] = [_float(row[2]) for row in rows]
    if not np.isfinite(eigenvalues).all() or not np.isfinite(coordinates).all():
        raise ValueError("Non-finite band energies or k-points in ABACUS eig_occ.txt")
    return coordinates, eigenvalues


def _fractional_kpoints(
    log: str, coordinates: npt.NDArray[np.float64], reduced_lattice: npt.NDArray[np.float64]
) -> npt.NDArray[np.float64]:
    """Match eig_occ Cartesian k-points to the full direct-coordinate table in the log."""
    # Cartesian k-points are printed in units of 2 pi / lattice constant.
    converted = coordinates @ reduced_lattice.T
    nk = converted.shape[1]
    header = re.search(r"^[ \t]*(?:IBZ|KPOINTS)[ \t]+DIRECT_X[ \t]+DIRECT_Y[ \t]+DIRECT_Z[ \t]+WEIGHT.*$", log, re.M)
    if header is None:
        raise ValueError("Missing direct k-point coordinates in ABACUS run log")
    rows = takewhile(str.strip, log[header.end() :].splitlines()[1:])
    matches = [re.match(rf"^\s*(\d+)\s+{_VECTOR}\s+", row) for row in rows]
    valid_rows = [match for match in matches if match is not None]
    if len(matches) != nk or [int(match[1]) for match in valid_rows] != list(range(1, nk + 1)):
        raise ValueError("Incomplete direct k-point table in ABACUS run log")
    kpoints = np.array([[_float(value) for value in match.groups()[1:]] for match in valid_rows])
    difference = converted - kpoints
    if not np.all(np.abs(difference - np.rint(difference)) <= _LOG_KPOINT_TOL):
        raise ValueError("K-point coordinates differ between the ABACUS run log and eig_occ.txt")
    return kpoints


def _atomic_sites(
    log: str, reduced_lattice: npt.NDArray[np.float64], nspin: int
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.bool_]]:
    """Read fractional positions and compare species and collinear moments."""
    header = re.search(
        r"^[ \t]*(DIRECT|CARTESIAN) COORDINATES[^\n]*\n[ \t]*atom[ \t]+x[ \t]+y[ \t]+z[^\n]*\n", log, re.M
    )
    natoms = int(_log_field(log, "TOTAL ATOM NUMBER", r"\d+"))
    if header is None or natoms < 1:
        raise ValueError("Missing atomic coordinates for ABACUS symmetry reconstruction")
    matches = [
        re.fullmatch(rf"\s*(\S+)\s+{_VECTOR}(?:\s+({_NUMBER}))?\s*", row)
        for row in log[header.end() :].splitlines()[:natoms]
    ]
    sites = [match.groups() for match in matches if match is not None]
    if len(sites) != natoms or (nspin > 1 and any(site[-1] is None for site in sites)):
        raise ValueError("Incomplete atom or moment table in ABACUS run log")
    positions = np.array([[_float(value) for value in site[1:4]] for site in sites])
    if header[1] == "CARTESIAN":
        positions = positions @ np.linalg.inv(reduced_lattice)
    species = np.array([site[0] for site in sites])
    same_site = species[:, None] == species
    if nspin > 1:
        moments = np.array([_float(site[4] or "0") for site in sites])
        same_site &= np.isclose(moments[:, None], moments, atol=_COORD_TOL, rtol=0.0)
    return positions, same_site


def _matches_motif(
    rotation: npt.NDArray[np.int_], positions: npt.NDArray[np.float64], same_site: npt.NDArray[np.bool_]
) -> bool:
    """Check whether a rotation and some translation preserve the decorated cell."""
    rotated = positions @ rotation.T
    for anchor in positions[same_site[0]]:
        displacement = (rotated - rotated[0] + anchor)[:, None, :] - positions
        matches = same_site & np.all(np.abs(displacement - np.rint(displacement)) <= _COORD_TOL, axis=-1)
        if np.all(matches.any(axis=1)):
            return True
    return False


def _symmetry(
    log: str, lattice: npt.NDArray[np.float64], reduced_lattice: npt.NDArray[np.float64], nspin: int, nk: int
) -> npt.NDArray[np.int_]:
    """Recover the rotations of the cell when ABACUS used spatial symmetry."""
    input_nk = int(_log_field(log, "nkstot", r"\d+"))
    if nk > input_nk:
        raise ValueError("K-point counts differ between the ABACUS run log and eig_occ.txt")
    if nk == input_nk or "SPACE GROUP OPERATIONS" not in log:
        if input_nk > 2 * nk:
            raise ValueError("Missing space-group information for symmetry-reduced ABACUS k-points")
        return np.eye(3, dtype=int)[None, :, :]

    positions, same_site = _atomic_sites(log, reduced_lattice, nspin)
    rotations = lattice_rotations(lattice, rtol=2e-5)
    symops = np.array([op for op in rotations if _matches_motif(op, positions, same_site)], dtype=int)
    if len(symops) == 0:
        raise ValueError("Could not recover the ABACUS point group from the run log")
    return symops


def _unique_kpoint_indices(
    kpoints: npt.NDArray[np.float64], eigenvalues: npt.NDArray[np.float64], symops: npt.NDArray[np.int_]
) -> list[int]:
    """Drop equivalent inputs before SKW fits one set of energies per star."""
    wrapped = kpoints % 1.0
    wrapped[wrapped == 1.0] = 0.0
    tree = KDTree(wrapped, boxsize=1.0)
    rotations = point_group(symops, time_reversal=True)
    keep = []
    seen: set[int] = set()
    for index, kpoint in enumerate(wrapped):
        if index in seen:
            continue
        equivalent = {item for group in tree.query_ball_point((kpoint @ rotations) % 1.0, _COORD_TOL) for item in group}
        if not np.allclose(eigenvalues[:, sorted(equivalent)], eigenvalues[:, index : index + 1], atol=1e-4, rtol=0.0):
            raise ValueError("Symmetry-equivalent ABACUS k-points have different band energies")
        seen.update(equivalent)
        keep.append(index)
    return keep


class AbacusParser:
    """Parser plugin for ABACUS run logs paired with eig_occ.txt."""

    name = "abacus"

    @staticmethod
    def input_files(filepath: str | Path) -> tuple[Path, Path]:
        """Resolve the run log and its sibling eigenvalue file for a run."""
        path = Path(filepath)
        if path.name == _EIGENVALUES or path.is_dir() or path.suffix.lower() == ".out":
            directory = path if path.is_dir() else path.parent
            if path.suffix.lower() == ".out":
                stdout = path.read_text(encoding="utf-8")
                output_dir = re.search(r"SEE INFORMATION IN\s*:\s*(.+)", stdout)
                if output_dir and (directory / output_dir[1].strip()).is_dir():
                    directory /= output_dir[1].strip()
            logs = [directory / name for name in _LOG_NAMES if (directory / name).is_file()]
            if len(logs) != 1:
                raise ValueError(f"Expected one ABACUS SCF/NSCF run log in {directory}; pass the log path explicitly")
            path = logs[0]
        bands = path.with_name(_EIGENVALUES)
        if not bands.is_file():
            raise FileNotFoundError(f"Missing ABACUS eigenvalue file: {bands}")
        return path, bands

    def parse(self, filepath: str | Path, iteration: str = "last") -> ParserResult:
        """Read a static collinear ABACUS run and normalize energies and coordinates.

        Args:
            filepath: Run log, output directory, or path to abacus.out or eig_occ.txt.
            iteration: Static ABACUS files support the default selector, ``last``.

        Returns:
            Band energies in eV, lattice in angstrom, k-points, and symmetry.

        Raises:
            ValueError: If the files are inconsistent or use an unsupported spin mode.

        """
        if iteration != "last":
            raise ValueError("ABACUS transport supports only the final electronic iteration")
        log_path, bands_path = self.input_files(filepath)
        log = log_path.read_text(encoding="utf-8")
        nspin = int(_log_field(log, "nspin", r"\d+"))
        if nspin not in (1, 2):
            raise ValueError("ABACUS transport supports nspin=1 (nonmagnetic) or nspin=2 (collinear)")
        nbands = int(_log_field(log, "Number of electronic states (NBANDS)", r"\d+"))
        if nbands <= 0:
            raise ValueError("ABACUS band count must be positive")
        fermi = _fermi_energy(log)
        lattice, reduced_lattice = _lattice(log)
        coordinates, eigenvalues = _band_data(bands_path, nspin, nbands)
        kpoints = _fractional_kpoints(log, coordinates, reduced_lattice)
        symops = _symmetry(log, lattice, reduced_lattice, nspin, len(kpoints))
        indices = _unique_kpoint_indices(kpoints, eigenvalues, symops)
        return ParserResult(
            kpoints[indices], eigenvalues[:, indices, :], fermi, nspin, nbands, len(indices), lattice, symops
        )


class AbacusDOSParser:
    """Reader for the Gaussian-smeared electronic DOS in ABACUS text output."""

    name = "abacus-dos"

    @staticmethod
    def parse(filepath: str | Path, fermi_energy: float, jspins: int | None = 1) -> DOSResult:
        """Read a DOS file or a pair of spin-resolved files on a common energy grid.

        Args:
            filepath: Total DOS file, or the first ``doss1*.txt`` for a collinear run.
            fermi_energy: Absolute Fermi energy in eV.
            jspins: Number of spin channels, or ``None`` to detect a spin-file pair.

        Returns:
            Smeared DOS in states/eV/cell, with energies relative to the Fermi level.

        """
        path = Path(filepath)
        paths = [path]
        if jspins is None:
            if path.name.startswith("doss2"):
                raise ValueError("Specify the first ABACUS spin-resolved DOS file (doss1*.txt)")
            paired = path.with_name(path.name.replace("doss1", "doss2", 1))
            jspins = 2 if path.name.startswith("doss1") and paired.is_file() else 1
        if jspins not in (1, 2) or not np.isfinite(fermi_energy):
            raise ValueError("ABACUS DOS requires one or two spin channels and a finite Fermi energy")
        if jspins == 2:  # noqa: PLR2004
            if not path.name.startswith("doss1"):
                raise ValueError("Specify the first ABACUS spin-resolved DOS file (doss1*.txt)")
            paths.append(path.with_name(path.name.replace("doss1", "doss2", 1)))
        data = [_read_smeared_dos(path) for path in paths]
        energies = data[0][:, 0]
        if any(not np.array_equal(channel[:, 0], energies) for channel in data[1:]):
            raise ValueError("ABACUS spin-resolved DOS files have different energy grids")
        return DOSResult(energies - fermi_energy, np.array([channel[:, 1:2] for channel in data]), fermi_energy)


def _read_smeared_dos(path: Path) -> npt.NDArray[np.float64]:
    """Read the latest DOS block and preserve the absolute eV energy grid."""
    content = path.read_text(encoding="utf-8")
    blocks = list(_IONIC_STEP.finditer(content))
    if not blocks:
        raise ValueError(f"Missing ionic step header in ABACUS DOS file {path}")
    block = content[blocks[-1].end() :]
    header = re.match(r"\s*(\d+)\s*# number of points\s*\n[ \t]*#.*energy\(eV\).*dos_smear\(1/eV\)", block)
    if header is None:
        raise ValueError(f"Missing energy or smeared DOS header in ABACUS DOS file {path}")
    data = np.loadtxt(block[header.end() :].splitlines()[1:], usecols=(0, 3), ndmin=2)
    if (
        not len(data)
        or len(data) != int(header[1])
        or not np.isfinite(data).all()
        or np.any(np.diff(data[:, 0]) <= 0.0)
    ):
        raise ValueError(f"Invalid energy grid or DOS values in ABACUS DOS file {path}")
    return data
