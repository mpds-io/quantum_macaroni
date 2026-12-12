"""Symmetry utilities for point-group construction."""

from itertools import product

import numpy as np
import numpy.typing as npt
from ase.geometry import minkowski_reduce


def lattice_rotations(lattice: npt.NDArray[np.float64], rtol: float) -> npt.NDArray[np.int_]:
    """Find integer rotations preserving the metric of a 3D direct lattice.

    Args:
        lattice: Cartesian lattice vectors stored as rows.
        rtol: Relative tolerance for the metric of the printed lattice.

    Returns:
        Rotations acting on column vectors of fractional coordinates.

    """
    reduced, basis = minkowski_reduce(lattice)
    metric = reduced @ reduced.T
    reciprocal_lengths = np.linalg.norm(np.linalg.inv(reduced), axis=0)
    candidates = []
    for length_squared in metric.diagonal():
        bounds = np.floor(np.sqrt(length_squared * (1.0 + rtol)) * reciprocal_lengths).astype(int)
        vectors = np.array(list(product(*(range(-bound, bound + 1) for bound in bounds))))
        norms = np.einsum("ni,ij,nj->n", vectors, metric, vectors)
        candidates.append(vectors[np.isclose(norms, length_squared, rtol=rtol, atol=0.0)])

    # Off-diagonal errors scale with the product of the two vector lengths.
    tolerance = rtol * np.sqrt(np.outer(metric.diagonal(), metric.diagonal()))
    rotations = np.array(list(product(*candidates)))
    rotated_metrics = rotations @ metric @ rotations.transpose(0, 2, 1)
    rotations = rotations[np.all(np.abs(rotated_metrics - metric) <= tolerance, axis=(1, 2))]
    inverse_basis = np.rint(np.linalg.inv(basis)).astype(int)
    return basis.T @ rotations.transpose(0, 2, 1) @ inverse_basis.T


def point_group(symops: npt.ArrayLike, time_reversal: bool) -> npt.NDArray[np.int_]:
    """Return unique point-group operations with optional time-reversal completion.

    Args:
        symops: Symmetry operations convertible to ``(nsym, 3, 3)`` integer array.
        time_reversal: Whether to add ``-R`` operations if inversion is missing.

    Returns:
        Unique point-group operations.

    """
    symops = np.reshape(np.asarray(symops, dtype=int), (-1, 3, 3))
    unique = [symops[0]]
    for op in symops[1:]:
        if not any(np.array_equal(op, ref) for ref in unique):
            unique.append(op)
    has_inv = any(np.array_equal(op, -np.eye(3, dtype=int)) for op in unique)
    # When inversion is absent, adding -R mimics the symmetry completion that time reversal
    # would otherwise contribute, which keeps the interpolation basis physically consistent.
    if not has_inv and time_reversal:
        return np.array(list(unique) + [-op for op in unique], dtype=int)
    return np.array(unique, dtype=int)
