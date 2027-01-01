"""Coverage and direction among records satisfying the same pre-chart rules."""
from tube import prepare, diagnostic, HERE, sys

if __name__=='__main__':
    try:
        prepare()
        from paired_compute import run
        run(HERE)
        print("Completed paired observation tables.",flush=True)
    except Exception as exc:
        diagnostic(exc)
        sys.exit(1)
