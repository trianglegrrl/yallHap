#!/usr/bin/env python3
"""
Run `mutmut run` and bound the memory of each mutant's run.

A mutant can turn a loop endless and fill memory long before mutmut's time limit: with
bayesian.py's _mass_by_ancestor walking to None forever, the hosted runner lost contact
and the run left no results. This watches the command's process tree. When a process
under one of its direct children (mutmut forks one per mutant) holds more resident
memory than the limit, that child is killed with SIGUSR2, which nothing else in the run
sends, so scripts/check_mutation.py reports the mutant as killed by the memory limit.
If the command itself goes over, it is stopped.

A resource limit (ulimit -v or -d) was not used: it raises MemoryError inside pytest,
which ends as an ordinary kill, or is caught by the code under test.

Usage:
    python scripts/mutation_memory_guard.py [--limit-mb N] -- mutmut run ...

Exit status: the command's own (128 + the signal when a signal ended it).
"""

from __future__ import annotations

import argparse
import contextlib
import os
import signal
import subprocess
import sys
import time

# Per process. The largest legitimate one in a run of the suite is several times smaller
# (measured in the commit that added this); 4 at the limit still fit a 16 GB runner
DEFAULT_LIMIT_MB = 2048
INTERVAL_S = 0.2  # an endless append grows a few hundred MB a second at most


def _processes() -> dict[int, tuple[int, int]]:
    """Every process: {pid: (parent's pid, resident KB)}."""
    out = subprocess.run(
        ["ps", "-A", "-o", "pid=,ppid=,rss="], capture_output=True, text=True, check=True
    ).stdout
    rows = (line.split() for line in out.splitlines())
    return {int(pid): (int(ppid), int(rss)) for pid, ppid, rss in rows}


def _tree(pid: int, children: dict[int, list[int]]) -> list[int]:
    """`pid` and everything under it, `pid` first."""
    found = [pid]
    for parent in found:  # grows as it is walked
        found.extend(children.get(parent, []))
    return found


def _kill(pids: list[int], first: signal.Signals) -> None:
    """Send `first` to the first process, then SIGKILL the rest."""
    for n, pid in enumerate(pids):
        with contextlib.suppress(ProcessLookupError):
            os.kill(pid, signal.SIGKILL if n else first)


def guard(command: list[str], limit_mb: int) -> int:
    """Run `command` under the limit and return its exit status."""
    process = subprocess.Popen(command)
    killed: set[int] = set()
    largest = 0
    while process.poll() is None:
        table = _processes()
        children: dict[int, list[int]] = {}
        for pid, (parent, _) in table.items():
            children.setdefault(parent, []).append(pid)
        killed &= table.keys()  # a pid that is gone may be reused
        for top in [process.pid, *children.get(process.pid, [])]:
            # the command is judged by itself, each child with everything under it
            members = [top] if top == process.pid else _tree(top, children)
            size = max(table.get(pid, (0, 0))[1] for pid in members) // 1024
            largest = max(largest, size)
            if size > limit_mb and top not in killed:
                killed.add(top)
                print(
                    f"memory guard: process {top} is at {size} MB, over the {limit_mb} MB "
                    "limit; killing it",
                    file=sys.stderr,
                    flush=True,
                )
                if top == process.pid:
                    _kill(_tree(top, children), signal.SIGKILL)
                else:
                    _kill(members, signal.SIGUSR2)
        time.sleep(INTERVAL_S)
    print(f"memory guard: largest resident size of one process: {largest} MB", file=sys.stderr)
    code = process.returncode
    return 128 - code if code < 0 else code


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--limit-mb",
        type=int,
        default=DEFAULT_LIMIT_MB,
        help="resident memory one process may hold (default: %(default)s)",
    )
    parser.add_argument("command", nargs="+", help="the command to run, after --")
    args = parser.parse_args()
    return guard(args.command, args.limit_mb)


if __name__ == "__main__":
    sys.exit(main())
