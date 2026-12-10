#!/usr/bin/env python3
"""Rebuild off-site weights for the bundled AFM dimers, plaquettes, and boxes."""

from collections import Counter
from itertools import product
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from CspinDMFT_finite_T.Configuration.Cubic3D_NSpin import (
    NN_DISPLACEMENTS_3D,
    cube_cluster_positions,
    square_plaquette_positions_3d,
    two_site_cluster_positions,
)
from CspinDMFT_finite_T.Configuration.Square2D_NSpin import rectangular_cluster_positions
from CspinDMFT_finite_T.Configuration.config_generator import (
    canonicalize_hypercubic_displacement,
    subtract_lattice_points,
)


ORDERED_VERSION = 3


def geometry(lattice, sites):
    if lattice == "CubicLattice":
        shapes = {2: two_site_cluster_positions, 4: square_plaquette_positions_3d,
                  8: cube_cluster_positions}
        return shapes[sites](), NN_DISPLACEMENTS_3D
    widths = {2: (2, 1), 4: (2, 2), 9: (3, 3)}
    return rectangular_cluster_positions(*widths[sites]), [(1, 0), (-1, 0), (0, 1), (0, -1)]


def unoriented_displacement(first, second):
    return min(subtract_lattice_points(second, first), subtract_lattice_points(first, second))


def order_config(path):
    with h5py.File(path) as config:
        couplings = config["spin-spin couplings"][:]
        sites = len(couplings)
        if sites == 7 or np.any(couplings < 0) or not np.any(couplings > 0):
            return False
        if config.attrs.get("correlation_weight_convention_version") == ORDERED_VERSION:
            return False
        if "local_b_representative" not in config.attrs:
            raise ValueError(f"{path}: split the local AFM weights first")
        categories = [tuple(pair) for pair in config["correlation_categories"][:]]
        weights = config["correlation weights"][:]

    points, nearest_neighbors = geometry(path.parent.name, sites)
    internal_bonds = [[subtract_lattice_points(q, p) in nearest_neighbors for q in points] for p in points]
    if not np.array_equal(couplings != 0, internal_bonds):
        raise ValueError(f"{path}: unexpected nearest-neighbor geometry")
    J = couplings.max()
    if np.any(couplings[couplings != 0] != J):
        raise ValueError(f"{path}: expected one nearest-neighbor coupling")

    point_set = set(points)
    external = [
        sorted({tuple(x + d for x, d in zip(p, delta)) for delta in nearest_neighbors} - point_set)
        for p in points
    ]
    original_pairs = {pair for pair in categories if pair[0] != pair[1]}
    retained = {unoriented_displacement(points[k], points[l]) for k, l in original_pairs}
    exact = {}
    rotated = {}
    # Prefer the existing measured pairs where they have the right displacement and colors.
    candidates = [(k, l) for k, l in product(range(sites), repeat=2) if k != l]
    candidates.sort(key=lambda pair: pair not in original_pairs and pair[::-1] not in original_pairs)
    for k, l in candidates:
        p, q = points[k], points[l]
        d = subtract_lattice_points(q, p)
        colors = (sum(p) % 2, sum(q) % 2)
        exact.setdefault((d, colors), (k, l))
        rotated.setdefault((canonicalize_hypercubic_displacement(d), colors), (k, l))

    counts = Counter()
    external_counts = Counter()
    for i, j in product(range(sites), repeat=2):
        for p, q in product(external[i], external[j]):
            displacement = unoriented_displacement(p, q)
            if p == q or displacement not in retained:
                continue
            external_counts[i, j, displacement] += 1
            # Use one lookup for an unordered external pair and reverse its
            # ordered representative when the bath endpoints arrive reversed.
            first, second = sorted((p, q))
            d = subtract_lattice_points(second, first)
            colors = (sum(first) % 2, sum(second) % 2)
            pair = exact.get((d, colors))
            if pair is None:
                pair = rotated[canonicalize_hypercubic_displacement(d), colors]
            k, l = pair if p == first else pair[::-1]
            counts[i, j, k, l] += 1

    stored_counts = Counter()
    for k, l in original_pairs:
        displacement = unoriented_displacement(points[k], points[l])
        multiplicity = 1 if (l, k) in original_pairs else 2
        for i, j in product(range(sites), repeat=2):
            count = multiplicity * weights[i, j, k, l] / J**2
            if count:
                if not np.isclose(count, round(count), rtol=0, atol=1e-12):
                    raise ValueError(f"{path}: expected an integer external-neighbor count")
                stored_counts[i, j, displacement] += round(count)
    if external_counts != stored_counts:
        raise ValueError(f"{path}: rebuilding would change the retained external displacements")

    weights[:, :, ~np.eye(sites, dtype=bool)] = 0
    for (i, j, k, l), count in counts.items():
        weights[i, j, k, l] = count * J**2
    np.testing.assert_array_equal(weights, weights.transpose(1, 0, 3, 2))
    sources = original_pairs | {(k, l) for _, _, k, l in counts}
    categories.extend(sorted((sources | {pair[::-1] for pair in sources}) - set(categories)))

    with TemporaryDirectory(dir=path.parent) as temp:
        updated = Path(temp) / path.name
        shutil.copy2(path, updated)
        with h5py.File(updated, "r+") as config:
            config["correlation weights"][...] = weights
            del config["correlation_categories"]
            config["correlation_categories"] = np.asarray(categories, dtype=np.uint32)
            config.attrs.modify("num_Categories", len(categories))
            config.attrs.modify("correlation_weight_convention_version", ORDERED_VERSION)
        updated.replace(path)
    return True


def main():
    root = Path(__file__).resolve().parents[1] / "Configuration_Data"
    for lattice in ("CubicLattice", "SquareLattice"):
        for path in sorted((root / lattice).glob("*_NN_J=*.hdf5")):
            if order_config(path):
                print(path)


if __name__ == "__main__":
    main()
