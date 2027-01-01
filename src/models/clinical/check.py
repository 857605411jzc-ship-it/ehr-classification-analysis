if not __debug__:
    raise RuntimeError("Assertions required")
import engine_sql, time
import sys

for db in sys.argv[1:] or ["MIMIC", "EICU"]:
    if db not in {"MIMIC", "EICU"}:
        raise ValueError("Expected MIMIC or EICU")
    t = time.monotonic()
    sql = engine_sql.compute(db)
    print(db, "SQL complete", len(sql), "elapsed", int(time.monotonic() - t), flush=True)
    import engine_py

    py = engine_py.compute(db)
    assert sql == py, (
        "unequal rows",
        len(sql),
        len(py),
        [sum(a[i] != b[i] for a, b in zip(sql, py)) for i in range(11)],
    )
    import summarize

    summarize.save(db, sql)
    print(db, "independent checks passed", len(sql), flush=True)
