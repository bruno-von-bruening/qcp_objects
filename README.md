# property_objects
Representation of properties with their object-oriented operations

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
