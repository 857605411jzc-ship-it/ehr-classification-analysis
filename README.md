# EHR classification analysis

Python 3.13. Run `python -B setup_source.py` to verify and extract the source, then `cd src`.

- `python -B clinical/controlled.py --plan` lists the clinical inputs and execution order. Use CPython 3.13.17 and `clinical/requirements.txt` in a separate environment for authorized runs. The external mapping is listed in `clinical/NOTICE.md`.
- `python -B models/run_all.py --out RESULTS` runs the simulation models.
- `python -B -m ehr_audit --help` lists classification checks.
- `python -B solver/flow.py reader INPUT.json` checks unrestricted counts. See `solver/flow.py` for the input schema.
- `python -B graphics/build.py --inputs INPUTS --out OUTPUT` renders figures and tables from separately supplied aggregate files.

Use `requirements.txt` for the numerical tools and rendering. The lab comparison also requires DuckDB 2.0.1 and PyArrow 27.0.0. Set `MIMIC_ROOT` and `EICU_ROOT` and run `models/clinical/check.py` followed by `models/clinical/replay_aggregate.py` from a secure working directory.

Inputs and results are excluded. MIMIC-IV 3.1 and eICU-CRD 2.0 require individual PhysioNet credentials and data use agreements.

## License

MIT for original software. Third-party terms are in `clinical/NOTICE.md`.

This material contains content from LOINC (http://loinc.org). LOINC is copyright © Regenstrief Institute, Inc. and the Logical Observation Identifiers Names and Codes (LOINC) Committee and is available at no cost under the license at http://loinc.org/license. LOINC® is a registered United States trademark of Regenstrief Institute, Inc.
