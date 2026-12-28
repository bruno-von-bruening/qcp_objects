# property_objects
Representation of properties with their object-oriented operations

## Surface and ESP files

`TriangulatedSurface("mesh.npz")` and `interaction_map.from_values_file("map.npz", mesh)`
accept uncompressed NumPy archives as well as JSON and YAML (plain, XZ or gzip). A compact map
stores its scalar array with the unit, vertex count, charge error and ordered
mesh hashes. The reader verifies these hashes before attaching the values.
Use `mapped.to_values_file("map.npz")` to write a compact map. The numeric
arrays and JSON metadata can be read with `numpy.load(..., allow_pickle=False)`.

## Command line

Use `qcp_objects` after installation or `python -m qcp_objects` with the
package on your Python path. Command names are case-insensitive.

```bash
qcp_objects DMP --mom tests/data/H2.mom --grid tests/data/H2_idsurf.json -o h2.map.json
qcp_objects ESP --trial h2.map.json --ref reference.map.json
qcp_objects EXPORT
qcp_objects EXPORT -f install/qcp_objects_env.yaml
```

DMP computes an electrostatic potential map. Use `--ranks max2` to include
ranks through quadrupoles. DMP writes its report to `results.yml`. ESP compares
two maps and writes the difference to `test.map.json` and its report to `results.yaml`.

EXPORT writes `package_versions.yaml` for `qcp_objects` and `qcp_global_utils`.
With `-f` it also writes a `test_*.yaml` copy with the dependency revision
updated. Add `--in-place` to update just the supplied recipe.

## Closed triangle meshes

`mesh.closed_topology()` measures a triangulated surface and returns
`(num_bodies, genus)`. Bodies are shells connected through triangle edges.
Genus is the total number of tunnels across those shells. Invalid meshes
raise `ValueError`. For a boolean test, use `mesh.check_if_closed()` or
`mesh.check_if_closed(bodies=1)` to also require a single shell.

Files produced by qcp_dens can carry these measurements in `mesh.meta.num_bodies`
and `mesh.meta.genus`. Older files may lack both fields. Call `closed_topology()`
to recompute them from the faces after editing a mesh.

## Native CamCASP stockholder solutions

```python
from qcp_objects.objects.isa import Stockholder_Partitioning

solution = Stockholder_Partitioning.from_file("solution.yaml")
path = solution.write_solution("h2.ISA", molecule_name="h2")
restored = Stockholder_Partitioning.from_file(path)
```

Native output supports uncontracted order-2 Gaussians in bohr. It rescales
coefficients to preserve the shape functions under CamCASP normalization.
Use `sites="h2.sites"` to match existing labels and check the site order,
atom types and coordinates. Without that file the geometry supplies the labels.
The writer marks unknown convergence as false. It writes the fitted Gaussian
shape functions without a tail correction. Use YAML or JSON to retain initial
coefficients or tabulated radial densities.

## Installation and local Git hooks

From the repository root, create the environment and enable the hooks for this
checkout. The recipe uses `..` to install the project from the parent of `install`.

```bash
(cd install && conda env create -f qcp_objects_env.yaml)
conda activate qcp_objects
git config --local core.hooksPath .githooks
```

Both hooks use `conda run` to run in `qcp_objects` without changing the
environment active in your shell. The pre-commit hook checks staged
whitespace, imports modules from `src`, and stages an updated dependency pin
when the installed `qcp_global_utils` build has a clean Git revision. Stage
any edits to the recipe first.

For each distinct commit at the tip of a ref being pushed, pre-push checks out
that commit in a temporary directory. It removes any existing `test_qcp_objects`
environment, recreates it from the committed `install/qcp_objects_env.yaml`,
and runs `python -B -I -m pytest tests` against the installed package.
Installation or test failures block the push. The last test environment remains
available for inspection.

Run `.githooks/pre-push` without arguments to test `HEAD` without pushing.
Uncommitted edits are excluded. The same environment replacement applies.

## Optional dependency for unit conversions

By default, `qcp_objects` uses the CODATA 2022 and SI constants documented in
[`config/units.py`](src/qcp_objects/config/units.py). If Pint is installed,
`qcp_objects` uses Pint’s constants instead. The last digits of measured
constants can vary with the Pint version.

To use Pint, run `python -m pip install pint` in the project environment.

## Cartesian multipole component ordering

The default for packed Cartesian multipoles is **lower-triangular**. It makes larger
symmetric tensors easier to read by grouping components by their largest axis
index. For example, at rank 3 the first group is `xxx`, the next is
`xxy, xyy, yyy`, and the remaining components contain `z`.

| Scheme | Packed quadrupole (rank 2) | Higher ranks |
| --- | --- | --- |
| `lower_triangular` | `xx, xy, yy, xz, yz, zz` | Compare labels from right to left, with `x < y < z`. |
| `upper_triangular` | `xx, xy, xz, yy, yz, zz` | Compare labels from left to right, with `x < y < z`. |
| `stone` | `xx, yy, zz, xy, xz, yz` | Ranks 3–4 follow the lower-triangular sequence in Stone’s table. Rank 5 extends that sequence. |

The `stone` packing follows the Cartesian row order at ranks 1–4 in [Stone’s GDMA manual, Table 2](https://www-stone.ch.cam.ac.uk/documentation/gdma/manual.pdf#page=6). The table ends at rank 4.

All three schemes use one charge component at rank 0. At rank 1, `stone` packs dipoles as `z, x, y` (Q10, Q11c, Q11s). The triangular schemes use `x, y, z`. Site coordinates use `x, y, z` for every scheme.
The choice applies to packed symmetric Cartesian components through rank 5. Rank 5 uses the site tag `32p` and has 11 Stone spherical or 21 packed Cartesian components.
ORIENT `.mom` files use Stone spherical components, whose order is fixed.

- `DistributedMultipoleMoments` and `MolecularMultipoleMoments` accept
  `ordering=` at construction. For a flat Cartesian input, specify the order
  the numbers already use. Molecular dictionaries with labels such as `xy`
  are packed in the requested order. Both models use that choice for ORIENT
  export, and store it in JSON.
- `polarizability_tensor` uses the selected order independently on the induced
  and field axes. For example, `xy@zz` selects the induced `xy` row and the
  field `zz` column. Localized and pairwise collections retain the order of
  each tensor when splitting by site or filtering by frequency.
- `convert_multipoles` accepts `ordering=` on its Cartesian conversions and
  both Stone matrix accessors. Pass `ordering="stone"` for Cartesian rows in Stone’s table order.

You can inspect component labels and repack an existing vector as follows.

```python
from qcp_objects.convention.multipolar_ordering import (
    CartesianComponentOrder as Order,
    commute_cartesian_components,
)

Order.LOWER_TRIANGULAR.labels(3)  # ('xxx', 'xxy', 'xyy', 'yyy', 'xxz', ...)
upper = commute_cartesian_components(
    [1, 2, 3, 4, 5, 6], rank=2,
    source=Order.LOWER_TRIANGULAR, target=Order.UPPER_TRIANGULAR,
)
# upper.tolist() == [1, 2, 4, 3, 5, 6]
```
