#!/usr/bin/env python3
"""Split the local correlation sources in the bundled nearest-neighbor AFM configs."""

from collections import deque
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import h5py
import numpy as np


def sublattices(couplings):
    """Color the connected internal nearest-neighbor graph, starting at site 0."""
    colors = np.full(len(couplings), -1)
    colors[0] = 0
    pending = deque([0])
    while pending:
        site = pending.popleft()
        for neighbor in np.flatnonzero(couplings[site]):
            expected = 1 - colors[site]
            if colors[neighbor] == -1:
                colors[neighbor] = expected
                pending.append(neighbor)
            elif colors[neighbor] != expected:
                raise ValueError("the nearest-neighbor graph must be bipartite")
    if set(colors) != {0, 1}:
        raise ValueError("the nearest-neighbor graph must be connected and have both sublattices")
    return colors


def split_config(path):
    with h5py.File(path) as config:
        couplings = config["spin-spin couplings"][:]
        if np.any(couplings < 0) or not np.any(couplings > 0):
            return False
        if "local_b_representative" in config.attrs:
            return False
        categories = config["correlation_categories"][:]
        weights = config["correlation weights"][:]

    colors = sublattices(couplings)
    local_pairs = categories[categories[:, 0] == categories[:, 1]]
    if local_pairs.tolist() != [[0, 0]] or np.any(np.diagonal(weights, axis1=2, axis2=3)[:, :, 1:]):
        raise ValueError(f"{path}: expected one local source at (0, 0)")

    local = weights[:, :, 0, 0]
    if np.any(local[colors[:, None] != colors[None, :]]):
        raise ValueError(f"{path}: opposite-sublattice bath sites cannot share a nearest neighbor")
    b_site = int(np.flatnonzero(colors == 1)[0])
    # A shared external neighbor has the opposite color from both bath sites.
    a_sites = colors == 0
    b_source = a_sites[:, None] & a_sites[None, :]
    weights[:, :, b_site, b_site] = np.where(b_source, local, 0)
    local[b_source] = 0
    categories = np.vstack((categories, np.array([[b_site, b_site]], dtype=categories.dtype)))

    with TemporaryDirectory(dir=path.parent) as temp:
        updated = Path(temp) / path.name
        shutil.copy2(path, updated)
        with h5py.File(updated, "r+") as config:
            config["correlation weights"][...] = weights
            del config["correlation_categories"]
            config["correlation_categories"] = categories
            config.attrs.modify("num_Categories", len(categories))
            config.attrs["local_b_representative"] = b_site
        updated.replace(path)
    return True


def main():
    root = Path(__file__).resolve().parents[1] / "Configuration_Data"
    for lattice in ("CubicLattice", "SquareLattice"):
        for path in sorted((root / lattice).glob("*_NN_J=*.hdf5")):
            if split_config(path):
                print(path)


if __name__ == "__main__":
    main()
