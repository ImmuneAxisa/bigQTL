#!/usr/bin/env python3
"""Sample peak aggregate RSS of a Linux command and its descendants."""

import argparse
import os
from pathlib import Path
import subprocess
import time


PAGE_BYTES = os.sysconf("SC_PAGE_SIZE")


def tree_rss(pid):
    pending = [pid]
    pages = 0
    while pending:
        proc = Path("/proc") / str(pending.pop())
        try:
            pages += int((proc / "statm").read_text().split()[1])
            pending.extend((proc / "task" / proc.name / "children").read_text().split())
        except (ProcessLookupError, FileNotFoundError):
            continue
    return pages * PAGE_BYTES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if not args.command:
        parser.error("Provide a command and its arguments")
    if not Path("/proc/self/statm").exists():
        parser.error("Linux procfs is required")
    peak = 0
    with subprocess.Popen(args.command) as process:
        while process.poll() is None:
            peak = max(peak, tree_rss(process.pid))
            time.sleep(0.01)
    print(f"sampled_peak_tree_rss_bytes={peak}", flush=True)
    return process.returncode


if __name__ == "__main__":
    raise SystemExit(main())
