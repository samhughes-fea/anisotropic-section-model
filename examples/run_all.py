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
exactly one shard and the shards finish at about the same time. On a pull request CI also sets
EXAMPLES_LANE=fast, which leaves out the examples over about a minute in RUN_TIMES; main, the
nightly run and a pull request labelled full-ci run them all.
"""

import argparse
import os
import runpy
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Rough full-solve time of each example in seconds, from a CI run (December 2026), used to
# balance the shards and to leave the slow ones out of the fast lane. An example not listed counts as DEFAULT_RUN_TIME; refresh the table when
# the shards drift apart (each CI shard prints its examples' times).
RUN_TIMES = {
    "01": 21, "02": 130, "03": 12, "04": 29, "05": 98, "06": 32, "07": 18, "08": 41, "09": 40, "10": 8,
    "11": 95, "12": 23, "13": 4, "14": 245, "15": 20, "16": 28, "17": 38, "18": 10, "19": 22, "40": 202,
    "41": 8, "42": 40, "43": 14, "44": 8, "45": 1, "46": 10, "47": 106, "48": 12, "49": 7, "50": 11,
    "51": 31, "52": 103, "53": 1, "54": 18, "55": 10, "56": 11, "57": 129, "58": 36, "59": 200, "62": 42,
    "63": 117,
    "64": 68,
}
DEFAULT_RUN_TIME = 30
SLOW = 60  # seconds from which the pull request fast lane leaves an example out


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
    if not args.only and os.environ.get("EXAMPLES_LANE") == "fast":
        slow = [s for s in scripts if RUN_TIMES.get(s.parent.name[:2], DEFAULT_RUN_TIME) >= SLOW]
        scripts = [s for s in scripts if s not in slow]
        print(f"Fast lane: leaving out {len(slow)} slow examples: {', '.join(s.parent.name[:2] for s in slow)}")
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
