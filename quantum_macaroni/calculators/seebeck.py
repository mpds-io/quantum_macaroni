"""Scalar Seebeck estimates from the electronic density of states."""

import numpy as np
import numpy.typing as npt
from scipy.integrate import trapezoid

from quantum_macaroni.core.constants import KB_EV
from quantum_macaroni.parsers.base import DOSResult


def calculate_seebeck_from_dos(
    dos: DOSResult, temperatures: npt.NDArray[np.float64], mu_shifts: npt.NDArray[np.float64]
) -> npt.NDArray[np.float64]:
    """Estimate Seebeck assuming a constant velocity-squared times relaxation time.

    Args:
        dos: Electronic DOS with one total-DOS column per spin channel.
        temperatures: One-dimensional array of temperatures in kelvin.
        mu_shifts: One-dimensional array of chemical-potential shifts from the Fermi energy in eV.

    Returns:
        Scalar coefficients in V/K with shape ``(n_mu, n_temperature)``.

    Raises:
        ValueError: If the input is invalid or the DOS has no numerical weight at a scan point.

    """
    if not np.isfinite(temperatures).all() or np.any(temperatures <= 0.0):
        raise ValueError("temperature must be finite and positive for a DOS Seebeck calculation")
    if not np.isfinite(mu_shifts).all():
        raise ValueError("chemical-potential shifts must be finite")
    if dos.nprojections != 1 or dos.nenergy < 2:  # noqa: PLR2004
        raise ValueError("DOS Seebeck requires at least two energies and one total DOS column per spin")

    density = dos.dos[:, :, 0].sum(axis=0)
    energy = dos.energies
    result = np.empty((len(mu_shifts), len(temperatures)), dtype=np.float64)
    for mu_index, shift in enumerate(mu_shifts):
        delta = energy - shift
        for temp_index, temperature in enumerate(temperatures):
            # The common 1/(k_B T) factor of the Fermi derivative cancels in L1/L0.
            decay = np.exp(-np.abs(delta) / (KB_EV * temperature))
            weight = density * decay / (1 + decay) ** 2
            l0 = trapezoid(weight, energy)
            l1 = trapezoid(delta * weight, energy)
            if l0 <= 0.0 or not np.isfinite([l0, l1]).all():
                raise ValueError(f"DOS moments are undefined at T={temperature:g} K and shift={shift:g} eV")
            # Delta in eV gives L1/L0 per elementary charge numerically in volts.
            result[mu_index, temp_index] = -l1 / l0 / temperature
    return result
