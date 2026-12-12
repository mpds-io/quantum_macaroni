"""Project command-line entry point."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

from quantum_macaroni import (
    AbacusDOSParser,
    AbacusParser,
    CrystalDOSSParser,
    DOSResult,
    available_calculators,
    available_parsers,
    calculate_spin_polarized_transport,
    get_parser,
)
from quantum_macaroni.calculators.seebeck import calculate_seebeck_from_dos

GRID_SPEC_LEN = 3
DEFAULT_CHECKPOINT_PATH = "transport_state.npz"
INPUT_DETECTION_BYTES = 16384


def _parse_scalar_or_grid(values: list[float], name: str) -> float | np.ndarray:
    """Parse either a scalar value or a [start, stop, npoints] specification."""
    if not np.isfinite(values).all():
        raise ValueError(f"{name} values must be finite")
    if len(values) == 1:
        return float(values[0])
    if len(values) != GRID_SPEC_LEN:
        raise ValueError(f"{name} must have 1 or 3 numbers")

    start, stop, npoints_raw = values
    npoints = int(round(npoints_raw))
    if not np.isclose(npoints_raw, npoints):
        raise ValueError(f"{name} third value must be an integer number of points")
    if npoints <= 0:
        raise ValueError(f"{name} number of points must be positive")
    if npoints == 1:
        return float(start)
    return np.linspace(float(start), float(stop), npoints, dtype=np.float64)


def _build_parser() -> argparse.ArgumentParser:
    """Create CLI parser for transport runs."""
    parser = argparse.ArgumentParser(description="Boltzmann transport calculator and electronic DOS reader")
    parser.add_argument("filepath", help="Band input (FLEUR, CRYSTAL, or ABACUS) or electronic DOS file")
    parser.add_argument("dos_filepath", nargs="?", help="Optional DOS file accompanying a CRYSTAL or ABACUS band input")
    parser.add_argument("--dos-file", "--doss", help="DOS file accompanying a CRYSTAL or ABACUS band input")
    parser.add_argument(
        "--seebeck-from-dos", action="store_true", help="Estimate scalar Seebeck directly from ABACUS electronic DOS"
    )
    parser.add_argument(
        "--fermi-energy", type=float, metavar="EV", help="Absolute Fermi energy in eV for --seebeck-from-dos"
    )
    parser.add_argument(
        "--fermi-source",
        choices=("outp", "doss"),
        default="doss",
        help="Fermi-energy reference for a combined outp/DOSS run (default: doss)",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        nargs="+",
        default=[300.0],
        metavar="T",
        help="Temperature input: one value (T) or three values (T_START T_END N)",
    )
    parser.add_argument(
        "--chemical-potential",
        type=float,
        nargs="+",
        default=[0.0],
        metavar="MU",
        help="Chemical potential shift(s) in eV: one value (MU) or three values (MU_START MU_END N)",
    )
    parser.add_argument("--tau", type=float, default=1e-14, help="Relaxation time in seconds")
    parser.add_argument(
        "--kmesh",
        type=int,
        nargs=3,
        default=[80, 80, 80],
        metavar=("NX", "NY", "NZ"),
        help="k-point mesh dimensions",
    )
    parser.add_argument("--lr-ratio", type=int, default=20, help="Interpolator star-vector ratio")
    parser.add_argument(
        "--band-window",
        type=float,
        nargs=2,
        default=[-3.0, 3.0],
        metavar=("EMIN", "EMAX"),
        help="Band window relative to Fermi level in eV",
    )
    parser.add_argument("--chunk-size", type=int, default=4096, help="Chunk size for batched evaluations")
    parser.add_argument(
        "--parser",
        choices=(*available_parsers(), CrystalDOSSParser.name),
        default=None,
        help="Input parser (default: detect the file format)",
    )
    parser.add_argument(
        "--calculator",
        choices=available_calculators(),
        default="boltzmann",
        help="Transport calculator",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Output JSON path (default: transport_results.json, dos_results.json, or seebeck_dos_results.json)",
    )
    parser.add_argument(
        "--checkpoint",
        default=DEFAULT_CHECKPOINT_PATH,
        help=f"Restartable .npz checkpoint path (default: {DEFAULT_CHECKPOINT_PATH})",
    )
    parser.add_argument(
        "--no-checkpoint",
        action="store_true",
        help="Disable checkpoint writing and resume for this run",
    )
    parser.add_argument(
        "--no-resume",
        action="store_true",
        help="Ignore an existing checkpoint and overwrite it as the run progresses",
    )
    return parser


def _to_jsonable(value: Any) -> Any:
    """Convert nested numpy-rich results to JSON-serializable structure."""
    converted: Any = value
    if isinstance(value, dict):
        converted = {str(key): _to_jsonable(item) for key, item in value.items()}
    elif isinstance(value, (list, tuple)):
        converted = [_to_jsonable(item) for item in value]
    elif isinstance(value, np.ndarray):
        converted = value.tolist()
    elif isinstance(value, np.floating):
        converted = float(value)
    elif isinstance(value, np.integer):
        converted = int(value)
    elif isinstance(value, np.bool_):
        converted = bool(value)
    return converted


def _input_parser(filepath: str) -> str:
    """Detect band or DOS input from its header and path."""
    path = Path(filepath)
    if path.is_dir():
        return AbacusParser.name
    with path.open(encoding="utf-8") as file_obj:
        prefix = file_obj.read(INPUT_DETECTION_BYTES).lstrip()
    if prefix.startswith("-%-") or (prefix.startswith("#") and "NPROJ" in prefix.splitlines()[0].upper()):
        return CrystalDOSSParser.name
    if (
        "Atomic-orbital Based Ab-initio Computation" in prefix
        or "Electronic state energy (eV) and occupations" in prefix
    ):
        return AbacusParser.name
    if path.suffix.lower() == ".outp" or (not prefix.startswith("<") and "CRYSTAL" in prefix):
        return "crystal-outp"
    return "fleur-outxml"


def _dos_payload(parsed: DOSResult, filepath: str, parser_name: str = CrystalDOSSParser.name) -> dict[str, Any]:
    """Return a JSON-compatible schema for parsed electronic DOS."""
    return {
        "parser": parser_name,
        "filepath": str(Path(filepath).resolve()),
        "energies": parsed.energies,
        "absolute_energies": parsed.absolute_energies,
        "dos": parsed.dos,
        "fermi_energy": parsed.fermi_energy,
        "jspins": parsed.jspins,
        "nenergy": parsed.nenergy,
        "nprojections": parsed.nprojections,
        "units": {"energies": "eV relative to Fermi energy", "fermi_energy": "eV", "dos": "states/eV/cell"},
    }


def _run_transport(args: argparse.Namespace, parser_name: str, dos: DOSResult | None) -> dict[Any, Any]:
    """Run band transport, optionally using the accompanying DOS Fermi reference."""
    temperature = _parse_scalar_or_grid(args.temperature, "temperature")
    chemical_potential = _parse_scalar_or_grid(args.chemical_potential, "chemical_potential")
    fermi_energy = None
    if dos is not None:
        bands = get_parser(parser_name).parse(args.filepath)
        if bands.jspins != dos.jspins:
            raise ValueError(f"Spin channels differ between outp ({bands.jspins}) and DOSS ({dos.jspins})")
        if args.fermi_source == "doss":
            fermi_energy = dos.fermi_energy
        print(f"Combined CRYSTAL input: transport Fermi reference from {args.fermi_source}")
    return calculate_spin_polarized_transport(
        args.filepath,
        temperature=temperature,
        chemical_potential=chemical_potential,
        tau=args.tau,
        kpoint_mesh=tuple(args.kmesh),
        lr_ratio=args.lr_ratio,
        band_window=tuple(args.band_window),
        chunk_size=args.chunk_size,
        parser=parser_name,
        calculator=args.calculator,
        checkpoint_path=None if args.no_checkpoint else args.checkpoint,
        resume_checkpoint=not args.no_resume,
        fermi_energy=fermi_energy,
    )


def _run_input(args: argparse.Namespace) -> tuple[dict[Any, Any], str]:
    """Dispatch DOS estimation, DOS export, or band transport."""
    if args.dos_filepath and args.dos_file:
        raise ValueError("Specify the accompanying DOS file either positionally or with --dos-file")
    dos_filepath = args.dos_filepath or args.dos_file
    if args.seebeck_from_dos:
        if dos_filepath or args.parser not in (None, AbacusParser.name):
            raise ValueError("--seebeck-from-dos takes an ABACUS DOS file as its primary input")
        return _run_seebeck_from_dos(args), "seebeck_dos_results.json"
    if args.fermi_energy is not None:
        raise ValueError("--fermi-energy requires --seebeck-from-dos")

    parser_name = args.parser or _input_parser(args.filepath)
    if parser_name == AbacusParser.name and dos_filepath:
        bands = get_parser(parser_name).parse(args.filepath)
        dos = AbacusDOSParser.parse(dos_filepath, bands.fermi_energy, bands.jspins)
        result = _run_transport(args, parser_name, None)
        result["dos"] = _dos_payload(dos, dos_filepath, AbacusDOSParser.name)
        result["meta"]["fermi_source"] = "abacus-log"
        return result, "transport_results.json"
    if dos_filepath and parser_name != "crystal-outp":
        raise ValueError("An accompanying DOS file requires CRYSTAL outp or ABACUS band input")
    if parser_name == CrystalDOSSParser.name:
        parsed_dos = CrystalDOSSParser().parse(args.filepath)
        return _dos_payload(parsed_dos, args.filepath), "dos_results.json"
    dos = CrystalDOSSParser().parse(dos_filepath) if dos_filepath else None
    result = _run_transport(args, parser_name, dos)
    if dos is not None:
        result["dos"] = _dos_payload(dos, dos_filepath)
        result["meta"]["fermi_source"] = args.fermi_source
    return result, "transport_results.json"


def _run_seebeck_from_dos(args: argparse.Namespace) -> dict[Any, Any]:
    """Run the scalar DOS estimate and format it with the band scan key convention."""
    fermi_energy = args.fermi_energy
    if fermi_energy is None:
        raise ValueError("--seebeck-from-dos requires --fermi-energy in eV for ABACUS DOS input")
    temperatures = np.atleast_1d(_parse_scalar_or_grid(args.temperature, "temperature"))
    shifts = np.atleast_1d(_parse_scalar_or_grid(args.chemical_potential, "chemical_potential"))
    dos = AbacusDOSParser.parse(args.filepath, fermi_energy, jspins=None)
    seebeck = calculate_seebeck_from_dos(dos, temperatures, shifts)
    result: dict[Any, Any] = {
        float(shift): {
            float(temperature): {"seebeck_avg": float(seebeck[mu_index, temp_index])}
            for temp_index, temperature in enumerate(temperatures)
        }
        for mu_index, shift in enumerate(shifts)
    }
    result["meta"] = {
        "parser": AbacusDOSParser.name,
        "method": "dos-constant-velocity-squared-times-relaxation-time",
        "fermi_energy": dos.fermi_energy,
        "jspins": dos.jspins,
        "units": {"temperature": "K", "chemical_potential_shift": "eV", "fermi_energy": "eV", "seebeck_avg": "V/K"},
    }
    return result


def main() -> None:
    """Run band transport, estimate Seebeck from DOS, or export DOS."""
    parser = _build_parser()
    args = parser.parse_args()
    try:
        result, default_output = _run_input(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    output = args.output or default_output
    json_payload = _to_jsonable(result)
    with open(output, "w", encoding="utf-8") as fobj:
        json.dump(json_payload, fobj, indent=2, ensure_ascii=False)
    print(f"\nSaved JSON results to {output}")


if __name__ == "__main__":
    main()
