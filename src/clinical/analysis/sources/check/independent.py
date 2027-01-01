"""Independent local streaming verification. Python 3.13, stdlib only.

The only file written is an aggregate JSON. No per-person logging or cache.
"""
from __future__ import annotations
import csv
from collections import defaultdict
from datetime import datetime, timedelta
import gzip
import hashlib
import json
from math import isfinite
from pathlib import Path
import re
import sys
import os

BASE = Path(os.environ["ICU_ROOT"]) / "MIMIC4_Data"
R = {"227510", "227511"}
D = {"226573", "226575", "226576", "226630"}
C = {str(n) for n in range(226569, 226577)} | {"226630"}
E = "226571"
HOURS = (24, 72)
dt = datetime.fromisoformat


def source(name):
    return BASE / (name + ".csv.gz")


def prefix(table, names):
    """Simple unquoted ID/time fields. Discard the unused suffix before decoding."""
    fields = names.split()
    n = len(fields)
    with gzip.open(source(table), "rb") as stream:
        if stream.readline().decode().strip().split(",")[:n] != fields:
            raise ValueError("unexpected schema")
        for raw in stream:
            pieces = raw.split(b",", n)[:n]
            if len(pieces) != n or any(b'"' in field for field in pieces):
                raise ValueError("unexpected prefix")
            yield tuple(field.decode("ascii") for field in pieces)


def observation_limits():
    """Collapse hospital data to a single time. No reason is returned."""
    cuts = {}
    for subject, admission, _, a, b in prefix(
        "hosp/admissions", "subject_id hadm_id admittime dischtime deathtime"
    ):
        if a or b:
            cuts[subject, admission] = min(dt(t) for t in (a,b) if t)
    limits = {}
    for subject, admission, stay, _, _, start, end in prefix(
        "icu/icustays", "subject_id hadm_id stay_id first_careunit last_careunit intime outtime"
    ):
        if start and end and dt(end) > dt(start):
            limits[stay] = min(dt(end), cuts.get((subject, admission), dt(end)))
    return limits


def adult_stays(limits):
    ages = {subject: int(age)-int(year) for subject, _, age, year in
            prefix("hosp/patients", "subject_id gender anchor_age anchor_year")
            if age and year}
    cohort = {}
    with gzip.open(source("icu/icustays"), "rt", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            stay, person = row["stay_id"], row["subject_id"]
            if stay not in limits or person not in ages:
                continue
            intime = dt(row["intime"])
            if ages[person] + intime.year < 18:
                continue
            week = dt(row["outtime"]) - intime >= timedelta(hours=168)
            cohort[stay] = (person, row["hadm_id"], intime, limits[stay], week)
    return cohort


def numeric(value):
    try:
        n = float(value)
    except ValueError:
        return -1.
    return n if isfinite(n) else -1.


def formula_sets():
    broad, main = set(), set()
    with gzip.open(source("icu/d_items"), "rt", newline="", encoding="utf-8") as f:
        for item in csv.DictReader(f):
            if item["linksto"] != "inputevents" or item["category"] != "Nutrition - Enteral":
                continue
            if item["unitname"] == "mL":
                broad.add(item["itemid"])
                if not re.search("ensure|boost|enlive",item["label"],re.I):
                    main.add(item["itemid"])
    return main, broad


def assign(stays, main, broad):
    starts = ({}, {})
    runs = defaultdict(list)
    with gzip.open(source("icu/inputevents"), "rt", newline="", encoding="utf-8") as f:
        rows = csv.reader(f)
        col = next(rows).index
        subj, adm, stay, start, end, item, amt, unit, rate, ru, status = map(
            col, "subject_id hadm_id stay_id starttime endtime itemid amount amountuom rate rateuom statusdescription".split()
        )
        for row in rows:
            if row[item] not in broad or row[stay] not in stays:
                continue
            if row[status].casefold() == "rewritten" or row[unit] not in ("mL", "L") or numeric(row[amt]) <= 0:
                continue
            s = row[stay]
            person, admission, intime, stop, _ = stays[s]
            if row[subj] != person or row[adm] != admission or not row[start]:
                continue
            t = dt(row[start])
            if (row[item] in main and row[end] and row[ru].casefold() in ("ml/hour", "ml/hr", "ml/h")
                    and numeric(row[rate]) > 0 and row[status] != "Bolus"):
                u = dt(row[end])
                if t < u:
                    runs[s].append((t, u))
            if not intime <= t < stop:
                continue
            key = t, int(s)
            if person not in starts[1] or key < starts[1][person]:
                starts[1][person] = key
            if row[item] not in main:
                continue
            if person not in starts[0] or key < starts[0][person]:
                starts[0][person] = key
    return starts, runs


def measures(stays, starts):
    targets = {str(s) for group in starts for _,s in group.values()}
    cases = defaultdict(list)
    wanted = R | C
    with gzip.open(source("icu/outputevents"), "rt", newline="", encoding="utf-8") as f:
        rows = csv.reader(f)
        col = next(rows).index
        subj, adm, stay, time, item, val, unit = map(
            col, "subject_id hadm_id stay_id charttime itemid value valueuom".split()
        )
        for row in rows:
            s = row[stay]
            if s not in targets or row[item] not in wanted or row[unit] != "mL":
                continue
            if (row[subj],row[adm]) != stays[s][:2] or not row[time]:
                continue
            n = numeric(row[val])
            if n >= 0:
                cases[s].append((dt(row[time]), row[item], 2 if n > 200 else 1))
    return cases


def masked(obj):
    if isinstance(obj, dict):
        return {k:masked(v) for k,v in obj.items()}
    if isinstance(obj, list):
        return [masked(x) for x in obj]
    return "<11" if isinstance(obj, int) and 0 < obj < 11 else obj


def summarize(group, stays, runs, cases, is_main):
    def matrix():
        return [[0]*3 for i in range(3)]
    stats = dict(n=len(group), raw_icu_gte_168h=0)
    windows = {h: dict(R_by_D=matrix(), R_by_C=matrix(), C_high_with_226571_high=0,
                       C_high_only_226571_high=0) for h in HOURS}
    hsh = hashlib.sha256()
    active = [0, 0, 0]
    for person in sorted(group,key=int):
        t0, stay = group[person]
        s = str(stay)
        stop, week = stays[s][3:]
        stats["raw_icu_gte_168h"] += int(week)
        states = []
        for h in HOURS:
            until = min(t0 + timedelta(hours=h), stop)
            values = [(at, item, level) for at,item,level in cases.get(s,())
                      if t0 <= at < until]
            def code(items):
                return max((lev for _,i,lev in values if i in items), default=0)
            r,d,c = code(R),code(D),code(C)
            states.extend([r,d,c])
            totals = windows[h]
            totals["R_by_D"][r][d] += 1
            totals["R_by_C"][r][c] += 1
            if c == 2 and code({E}) == 2:
                totals["C_high_with_226571_high"] += 1
                if code(C-{E}) < 2:
                    totals["C_high_only_226571_high"] += 1
        if is_main:
            at = min((at for at,item,_ in values if item in R or item in D),default=None)
            if at is not None:
                matches = sum(a <= at < b for a,b in runs.get(s,()))
                active[min(matches,2)] += 1
            hsh.update((",".join(map(str, (int(person), stay, t0.isoformat(" ", "seconds"), *states)))+"\n").encode("ascii"))
    if is_main:
        stats["first_72h_RD"] = dict(any_record=sum(active), one_segment=active[1])
        stats["sha256"] = hsh.hexdigest()
    stats["windows"] = windows
    return stats


def main():
    stays = adult_stays(observation_limits())
    main_items, broad_items = formula_sets()
    print("Prepared blinded time limits and item dictionary.", flush=True)
    starts, runs = assign(stays, main_items, broad_items)
    print("Completed input stream.", flush=True)
    cases = measures(stays, starts)
    print("Completed output stream.", flush=True)
    result = dict(main_items=len(main_items), broad_items=len(broad_items),
                  main=summarize(starts[0], stays, runs, cases, True),
                  broad=summarize(starts[1], stays, runs, cases, False))
    Path(__file__).with_name("aggregate.json").write_text(
        json.dumps(masked(result), indent=2, ensure_ascii=True)+"\n", encoding="ascii"
    )
    print("Completed aggregate checks.", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print("Verification stopped (" + type(e).__name__ + ").", file=sys.stderr)
        sys.exit(1)
