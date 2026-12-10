# Normalized cubic configurations

`Configuration_Data/CubicLattice/` includes both signs of
`J=0.40825` for clusters with `N=2,4,7,8`. The filenames round the coupling
to five decimal places; stored values retain full precision at
`|J|=1/sqrt(6)`, so the six nearest neighbors give `sum_i J_i0^2=1`.
For example, from `CspinDMFT_Keldysh/`, select the AFM dimer with:

```sh
./executable_DOUBLE.out --project=CubicLattice --config=Cubic_3D_N=2_NN_J=0.40825
```

The original `J=±0.5` configurations remain available. The normalized copies
preserve their cluster geometry and correlation categories, scale internal
couplings and expectation weights by `2/sqrt(6)`, and scale correlation
weights by `2/3`. The normalization includes both internal and bath neighbors
and holds separately at every cluster site.

To generate the normalized files from the originals, run
`python3 Configuration/make_normalized_cubic.py`. This requires NumPy and h5py
and refuses to overwrite existing target files.

## AFM local correlations

The bundled cubic and square AFM configurations store one local correlation
per sublattice. Nearest-neighbor bath contributions from a shared external
site use the local representative on that external site's sublattice. In
the cubic dimer, bath 1 uses correlation `2-2` and bath 2 uses `1-1`,
both with weight `5 J^2`. The cubic seven-site star has no external neighbors
at the center. All local bath contributions to the arms come from the center's
sublattice.

Run `python3 Configuration/split_afm_local_weights.py` from the solver
directory to apply this local split to the bundled nearest-neighbor files.
The migration preserves off-site weights and site-pair labels. An older
preparation checkpoint with only the first local representative seeds the
added one from the isolated cluster Hamiltonian.

## Ordered AFM pairs

The bundled AFM dimers, plaquettes, square nine-site cluster, and cubic
eight-site cluster use ordered off-site weights. Each external pair keeps
its sublattice at each endpoint. The mapping first tries the same
displacement and then a lattice rotation or reflection with the same ordered
sublattices. The sum retains the same external displacements as before.
Configurations store both orientations, each with its own weight. The
reader checks `W[i,j,k,l] == W[j,i,l,k]`. The cubic seven-site star keeps
the previous off-site mapping.

Run `python3 Configuration/order_afm_pair_weights.py` from the solver
directory to regenerate these weights after splitting the local weights.
The ordered files use `correlation_weight_convention_version=3`. On import,
an older checkpoint can seed a missing ordered pair from its saved reverse
by reflecting imaginary time, transposing the spin labels and conjugating.
New pairs with neither orientation saved use the isolated cluster.

## Legacy correlation weight convention

Correlation weights are stored per source-pair orientation. For an off-diagonal
representative whose reverse is absent from `correlation_categories`, the solver
counts the stored weight twice. Diagonal pairs and explicitly listed reverse
pairs are counted once. Configuration files identify this as
`correlation_weight_convention_version=2`.

External legacy configurations must halve off-diagonal weights when the reverse
pair is absent, then set that version attribute to 2. Do not modify diagonal
weights, explicitly ordered pairs, or expectation weights.
