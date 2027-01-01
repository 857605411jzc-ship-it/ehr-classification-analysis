import pyarrow as pa, pyarrow.csv as ac, pyarrow.compute as pc
from pathlib import Path
import math, os
from datetime import datetime as date


def compute(db):
    root = Path(os.environ[db + "_ROOT"])

    def reader(name, keys, match=None):
        keys = keys.split()
        inp = ac.open_csv(
            str(root / (name + ".csv.gz")),
            read_options=ac.ReadOptions(block_size=4 << 20, use_threads=False),
            parse_options=ac.ParseOptions(newlines_in_values=True),
            convert_options=ac.ConvertOptions(
                include_columns=keys, column_types={k: pa.binary() for k in keys}
            ),
        )
        for batch in inp:
            if match is not None:
                use = pc.is_in(batch.column(0), value_set=pa.array(list(match), type=pa.binary()))
                batch = batch.filter(use)
            for row in zip(*(col.to_pylist() for col in batch.columns)):
                yield tuple(v.decode("utf8", "replace") if v else "" for v in row)

    keys = {}
    base = {}
    beg = {}
    if db == "MIMIC":
        for h, p, unit, tm, s in reader(
            "icu/icustays", "hadm_id subject_id first_careunit intime stay_id"
        ):
            if h not in keys or (tm, int(s)) < keys[h][:2]:
                keys[h] = (tm, int(s), p, unit)
        ppl = {
            p: (g, int(aa) - int(ay))
            for p, g, aa, ay in reader(
                "hosp/patients", "subject_id gender anchor_age anchor_year"
            )
        }
        for h, p, ad, src in reader(
            "hosp/admissions", "hadm_id subject_id admittime admission_location"
        ):
            if h not in keys:
                continue
            dt, _, sub, unit = keys[h]
            assert p == sub
            g, off = ppl[p]
            t = date.fromisoformat(dt)
            age = t.year + off
            if age < 18:
                continue
            beg[h] = t
            base[h] = [
                0,
                age >= 65,
                g == "F",
                (t - date.fromisoformat(ad)).total_seconds() >= 86400,
                src == "EMERGENCY ROOM",
                unit in ["Surgical Intensive Care Unit (SICU)", "Trauma SICU (TSICU)"],
                0,
                0,
                0,
                0,
            ]
        del ppl
        ch = reader(
            "hosp/labevents", "itemid hadm_id charttime valuenum valueuom", [b"50931", b"50813"]
        )
    else:
        for h, v, k, hos, a, sex, m, src, unit in reader(
            "patient",
            "patienthealthsystemstayid unitvisitnumber patientunitstayid hospitalid age gender hospitaladmitoffset hospitaladmitsource unittype",
        ):
            if v == "1" and (h not in keys or int(k) < int(keys[h][0])):
                keys[h] = (k, hos, a, sex, m, src, unit)
        for k, hos, a, sex, m, src, unit in keys.values():
            if a == "> 89":
                n = 90
            elif a.isdigit():
                n = int(a)
            else:
                continue
            if n >= 18:
                base[k] = [
                    int(hos),
                    n >= 65,
                    sex == "Female",
                    int(m or "0") <= -1440,
                    src == "Emergency Department",
                    unit == "SICU",
                    0,
                    0,
                    0,
                    0,
                ]
        ch = reader(
            "lab",
            "labname patientunitstayid labresultoffset labresult labmeasurenamesystem",
            [b"glucose", b"lactate"],
        )
    for name, h, ts, v, u in ch:
        if h not in base or not ts or not v:
            continue
        try:
            x = float(v)
        except ValueError:
            continue
        if not math.isfinite(x) or x < 0:
            continue
        if name in ["glucose", "50931"]:
            if u.strip().lower() != "mg/dl":
                continue
            i = 6
            val = 2 if x > 180 else 1
        else:
            if u.strip().lower() != "mmol/l":
                continue
            i = 8
            val = 2 if x > 2 else 1
        d = (date.fromisoformat(ts) - beg[h]).total_seconds() if db == "MIMIC" else int(ts) * 60
        if 0 <= d < 24 * 3600:
            base[h][i] = max(val, base[h][i])
        if -6 * 3600 <= d < 18 * 3600:
            base[h][i + 1] = max(val, base[h][i + 1])
    return [(k, *map(int, base[k])) for k in sorted(base)]
