#!/usr/bin/env python3
"""Time Parquet output across separate R package installations."""

import argparse
import json
import os
from pathlib import Path
import platform
import random
import shutil
import statistics
import subprocess
import time

from profile_rss import tree_rss


OLD = "old_native"
NEW = "arrow_native"
LEGACY = "legacy"
SEED = 123456
BENCHMARKS = Path(__file__).resolve().parent


def save_report(report, path):
    path.write_text(json.dumps(report, indent=2) + "\n")


def run_observed(command, env, log):
    peak = 0
    with log.open("w") as stream, subprocess.Popen(
        command, env=env, stdout=stream, stderr=subprocess.STDOUT
    ) as process:
        while process.poll() is None:
            peak = max(peak, tree_rss(process.pid))
            time.sleep(0.01)
    return process.returncode, peak


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--old-library", type=Path, required=True)
    parser.add_argument("--new-library", type=Path, required=True)
    parser.add_argument("--rscript", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--permutations", type=int, default=0,
                        help="Validate native permutation output without warmup or legacy")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    if args.permutations < 0 or args.permutations == 1:
        parser.error("--permutations must be zero or at least two")

    rscript = args.rscript.resolve(strict=True)
    work = args.work_dir.resolve()
    work.mkdir(parents=True)
    inputs = args.inputs.resolve(strict=True)
    source = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=BENCHMARKS, text=True
    ).strip()
    libraries = {
        OLD: args.old_library.resolve(strict=True),
        NEW: args.new_library.resolve(strict=True),
    }
    native_method = "native_permutation_parquet" if args.permutations else "native_nominal_parquet"
    methods = dict.fromkeys((OLD, NEW), native_method)
    if not args.permutations:
        libraries[LEGACY] = libraries[OLD]
        methods[LEGACY] = "current_nominal_parquet"
    threads = dict.fromkeys(
        ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
         "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "R_DATATABLE_NUM_THREADS"],
        "1",
    )
    env = {
        **os.environ,
        **threads,
        "BIGQTL_BENCH_MAP_DOSAGES": "1",
        "BIGQTL_BENCH_NOMINAL_ONLY": "0" if args.permutations else "1",
        "BIGQTL_BENCH_PERMUTATIONS": str(args.permutations or 1000),
        "BIGQTL_BENCH_THREADS": "1",
        "BIGQTL_BENCH_RPROF_FILE": "",
        "FASTQTL_BIN": "",
        "PATH": f"{rscript.parent}:{os.environ['PATH']}",
    }
    report = {
        "source_head": source,
        "source_is_modified": bool(subprocess.check_output(
            ["git", "status", "--short"], cwd=BENCHMARKS, text=True
        ).strip()),
        "host": platform.platform(),
        "rscript": str(rscript),
        "inputs": json.loads((inputs / "inputs.json").read_text()),
        "libraries": {name: str(path) for name, path in libraries.items()},
        "configuration": {
            "repeats_excluding_warmup": args.repeats,
            "warmups_per_method": 0 if args.permutations else 1,
            "permutations": args.permutations,
            "randomization_seed": SEED,
            "workers": 1,
            "threads": threads,
            "mapped_float32_dosages": True,
            "default_output_arguments": True,
            "peak_rss_sampling_interval_s": 0.01,
            "elapsed_scope": "R scan and disk output, excluding setup",
            "rss_scope": "Fresh R process and descendants, including setup",
        },
        "runs": [],
    }
    cpu_info = Path("/proc/cpuinfo").read_text().splitlines()
    report["cpu_models"] = sorted({
        line.split(":", 1)[1].strip() for line in cpu_info if line.startswith("model name")
    })
    for file in ("cpu.max", "memory.max"):
        setting = Path("/sys/fs/cgroup") / file
        if setting.exists():
            report.setdefault("cgroup_limits", {})[file] = setting.read_text().strip()
    rng = random.Random(SEED)
    for iteration in range(1 if args.permutations else 0, args.repeats + 1):
        order = list(methods)
        rng.shuffle(order)
        for method in order:
            name = f"{iteration}-{method}"
            output = work / name
            log = work / f"{name}.log"
            print(f"{name}, writing log to {log}", flush=True)
            run_env = {**env, "R_LIBS": str(libraries[method]),
                       "BIGQTL_BENCH_PROFILE_METHOD": methods[method],
                       "BIGQTL_BENCH_PROFILE_OUTPUT": str(output)}
            status, peak = run_observed(
                [str(rscript), str(BENCHMARKS / "run_geuvadis.R"), str(inputs)],
                run_env, log,
            )
            sample = {"method": method, "iteration": iteration, "status": status,
                      "sampled_peak_tree_rss_bytes": peak}
            report["runs"].append(sample)
            if status:
                sample["failure_log_tail"] = log.read_text().splitlines()[-15:]
                save_report(report, args.report)
                return status
            metadata = json.loads((output / "profile.json").read_text())
            expected_library = libraries[method]
            dll = Path(metadata["package_dll"]).resolve(strict=True)
            if not dll.is_relative_to(expected_library):
                raise RuntimeError(f"{method} unexpectedly loaded {dll}")
            report.setdefault("package_metadata", {})[method] = {
                key: metadata.pop(key) for key in ["package_dll", "package_dll_sha256", "session"]
            }
            sample.update(metadata)
            artifacts = [file for file in (output / "profile").rglob("*") if file.is_file()]
            sample["output_bytes"] = sum(file.stat().st_size for file in artifacts)
            sample["parquet_files"] = sum(file.suffix == ".parquet" for file in artifacts)
            if iteration != 1:
                shutil.rmtree(output)
            save_report(report, args.report)

    summary = {}
    for method in methods:
        runs = [run for run in report["runs"] if run["method"] == method and run["iteration"]]
        elapsed = [run["elapsed_s"] for run in runs]
        summary[method] = {
            "median_elapsed_s": statistics.median(elapsed),
            "min_elapsed_s": min(elapsed),
            "max_elapsed_s": max(elapsed),
            "median_peak_rss_bytes": statistics.median(
                run["sampled_peak_tree_rss_bytes"] for run in runs
            ),
            "output_bytes": runs[0]["output_bytes"],
            "parquet_files": runs[0]["parquet_files"],
        }
    report["summary"] = summary
    parity_path = work / "parity.json"
    legacy = "-" if args.permutations else str(work / f"1-{LEGACY}" / "profile")
    mode = ["permutation"] if args.permutations else []
    status, peak = run_observed(
        [str(rscript), str(BENCHMARKS / "compare_arrow_output.R"),
         *(str(work / f"1-{method}" / "profile") for method in [NEW, OLD]),
         legacy, str(parity_path), *mode],
        {**env, "R_LIBS": str(libraries[NEW])},
        work / "parity.log",
    )
    report["parity"] = {"status": status, "sampled_peak_tree_rss_bytes": peak}
    if parity_path.exists():
        report["parity"].update(json.loads(parity_path.read_text()))
    if status:
        report["parity"]["failure_log_tail"] = (work / "parity.log").read_text().splitlines()[-15:]
    save_report(report, args.report)
    return status


if __name__ == "__main__":
    raise SystemExit(main())
