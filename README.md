# EHR classification analysis

Python and SQL for comparing electronic health record classifications.

## Aggregate inputs

Use Python 3.13. Extract the separate aggregate archive to a directory named
`inputs` beside `src`. The directory must contain `INDEX_MACHINE_TABLES.csv`.
Run from the repository root with a new output directory.

```sh
python -B setup_source.py
python -m pip install -r src/requirements.txt
python -B src/graphics/build.py --inputs inputs --out output
```

## Modules

Run the following commands from `src`.

- `python -B -m ehr_audit --help` lists the classification checks.
- `python -B solver/flow.py reader INPUT.json` bounds counts from permitted aggregates.
- `python -B models/run_all.py --out RESULTS` runs the simulations.
- `python -B clinical/controlled.py --plan` lists inputs and processing steps.

## Restricted inputs

MIMIC-IV 3.1 and eICU-CRD 2.0 require separate PhysioNet authorization.
Use CPython 3.13.17 with `src/clinical/requirements.txt` in a separate
environment for the clinical workflow. See `src/clinical/NOTICE.md` for
the external mapping.

For laboratory comparisons, add DuckDB 2.0.1 and PyArrow 27.0.0 to the
numerical environment. Set `MIMIC_ROOT` and `EICU_ROOT` in an authorized
workspace. Run `models/clinical/check.py` and then
`models/clinical/replay_aggregate.py` from `src`.

## License

MIT for original software. Third-party terms are in `src/clinical/NOTICE.md`.

This material contains content from LOINC (http://loinc.org). LOINC is copyright © Regenstrief Institute, Inc. and the Logical Observation Identifiers Names and Codes (LOINC) Committee and is available at no cost under the license at http://loinc.org/license. LOINC® is a registered United States trademark of Regenstrief Institute, Inc.
