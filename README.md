# property_objects
Representation of properties with their object-oriented operations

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
ranks through quadrupoles. ESP compares two maps and writes the difference
to `test.map.json`. Both commands write `results.yaml` in the current directory.

EXPORT writes `package_versions.yaml` for `qcp_objects` and `qcp_global_utils`.
With `-f` it also writes a `test_*.yaml` copy with the dependency revision
updated. Add `--in-place` to update just the supplied recipe.

# Installaion

Install into new conda environment:
```
conda create -f qcPROP_env.yaml
python3 -m pip install --upgrade build
python3 -m build; python3 -m pip install .
pip install qc-grid qc-iodata qc-gbasis
```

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
