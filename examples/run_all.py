#!/usr/bin/env python3
"""Run every example in order and report which ones succeeded.

Every example checks its results against its references (closed forms, published values,
shell models) and raises if one is out of tolerance, so this is also the examples' test.

Usage:
    python examples/run_all.py                 # every example, full run
    python examples/run_all.py 08 09           # only the examples whose number is given
    python examples/run_all.py --reuse         # redraw and re-check from data/results.json where
                                               # an example has it (01 and 02 always solve)
    python examples/run_all.py --shard 2/4     # only the second of four shares (CI's parallel jobs)

CI's examples job runs as parallel shards: it sets EXAMPLES_SHARD (from 1) and EXAMPLES_SHARDS,
read when --shard is not given. The shares are balanced by RUN_TIMES, so every example runs in
exactly one shard and the shards finish at about the same time.
"""

import argparse
import os
import runpy
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Rough full-solve time of each example in seconds, from a CI run (December 2026), used only to
# balance the shards. An example not listed counts as DEFAULT_RUN_TIME; refresh the table when
# the shards drift apart (each CI shard prints its examples' times).
RUN_TIMES = {
    "01": 14, "02": 86, "03": 15, "04": 29, "05": 91, "06": 30, "07": 8, "08": 23, "09": 32,
    "10": 9, "11": 56, "12": 16, "13": 3, "14": 82, "15": 17, "16": 35, "17": 49, "18": 9,
    "19": 21, "40": 164, "41": 5, "42": 32, "43": 6, "44": 17, "45": 1, "46": 11, "47": 147,
    "48": 14, "49": 8, "50": 10, "51": 16, "52": 70, "53": 5, "54": 20, "55": 12, "56": 20, "57": 130, "58": 80, "59": 245, "62": 75, "63": 100,
}
DEFAULT_RUN_TIME = 30


def shard_of(scripts: list[Path], shard: int, shards: int) -> list[Path]:
    """The scripts of one shard (1-based) of ``shards``: longest first onto the least-loaded."""
    if not 1 <= shard <= shards:
        raise SystemExit(f"shard {shard} is not between 1 and {shards}")
    load = [0.0] * shards
    owner = {}
    for script in sorted(scripts, key=lambda s: (-RUN_TIMES.get(s.parent.name[:2], DEFAULT_RUN_TIME), s.name)):
        i = min(range(shards), key=lambda k: (load[k], k))
        load[i] += RUN_TIMES.get(script.parent.name[:2], DEFAULT_RUN_TIME)
        owner[script] = i
    return [s for s in scripts if owner[s] == shard - 1]


def parse_shard(text: str) -> tuple[int, int]:
    try:
        shard, shards = (int(x) for x in text.split("/"))
    except ValueError:
        raise SystemExit(f"--shard takes i/N, such as 2/4, not {text!r}") from None
    return shard, shards


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("only", nargs="*", help="example numbers to run (default: all)")
    parser.add_argument("--reuse", action="store_true", help="pass --reuse to the examples that support it")
    parser.add_argument("--shard", metavar="I/N",
                        help="run only share I of N (default: EXAMPLES_SHARD/EXAMPLES_SHARDS, else all)")
    args = parser.parse_args()
    scripts = sorted(p for p in HERE.glob("[0-9][0-9]_*/*.py") if not p.name.startswith("_"))
    if args.only:
        scripts = [s for s in scripts if s.parent.name[:2] in args.only]
    if args.shard is None and int(os.environ.get("EXAMPLES_SHARDS") or 1) > 1:
        args.shard = f"{os.environ.get('EXAMPLES_SHARD', '')}/{os.environ['EXAMPLES_SHARDS']}"
    if args.shard is not None:
        shard, shards = parse_shard(args.shard)
        scripts = shard_of(scripts, shard, shards)
        print(f"Shard {shard} of {shards}: {', '.join(s.parent.name[:2] for s in scripts) or 'no examples'}")
    failures = []
    for script in scripts:
        print(f"\n=== {script.parent.name} ===", flush=True)
        start = time.perf_counter()
        argv = sys.argv
        sys.argv = [str(script)] + (["--reuse"] if args.reuse and "--reuse" in script.read_text(encoding="utf-8") else [])
        try:
            runpy.run_path(str(script), run_name="__main__")
        except (Exception, SystemExit) as exc:  # keep going so one broken example does not hide the rest
            if not (isinstance(exc, SystemExit) and exc.code in (0, None)):
                traceback.print_exc()
                failures.append(script.parent.name)
        finally:
            sys.argv = argv
        print(f"({time.perf_counter() - start:.1f} s)", flush=True)
    print(f"\n{len(scripts) - len(failures)} of {len(scripts)} examples ran and passed their checks"
          + (f"; failed: {', '.join(failures)}" if failures else ""))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
