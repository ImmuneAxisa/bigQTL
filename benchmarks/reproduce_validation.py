#!/usr/bin/env python3
"""Install, prepare and rerun the validation vignette's GEUVADIS benchmarks.

Linux x86_64, Python >=3.12 and R >=4.2; OS prerequisites are in the vignette.
All subprocess output goes to numbered logs; existing benchmark reports are
never replaced. No sudo, system package installation or source edits are used.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
from urllib.request import urlopen
import zipfile

ROOT = Path(__file__).resolve().parents[1]
FASTQTL = "3af620bac046b6e4ec06e26c95c7135e6d415c80"
PLINK_URL = ("https://github.com/chrchang/plink-ng/releases/download/"
             "v2.0.0-b.1.5/plink2_linux_x86_64.zip")
PLINK_ZIP_SHA = "7565933c1598937cb6bc610461eb5f3b90b6ae786ea09a14ab4ff08b24134051"
PLINK_SHA = "6383e2c71afd3511f83fe73e51733c29fe5fa5f50e09b46defab783efa0d09b3"
TOOLS = {
    "fastQTL.static": ("bin/fastQTL.static", "d09fa0746561d6371c95ca44f12f34e014f849f38a9c636e8edcf8920e635ae7"),
    "bgzip": ("lib/Tabix/bgzip", "f45d29d30864019299f643527bfcf5581d523d1aeea1b4141cf8a3bc79103b13"),
    "tabix": ("lib/Tabix/tabix", "c5eb51dec22bab1855d3dd771bbfabf373433ddcf3327d65339882db23325358"),
}
ARCHIVES = {
    "initial": "dac84cd05ffabf6182eec2a605f87034c1ddbb1f",
    "initial-harness": "1b77908b62b57cc60bddc606a3ed6793a13a5dba",
    "univlinreg": "bb0465620b36d3bbf7dcf274aa1ff5ce2ab521b0",
    "univlinreg-harness": "fe00232d9bcadf7dcc02a98c9c6ec7575e777224",
    "pre-arrow": "75344eb585791ffd7192ca4baf9ba116f0fdb83e",
    "arrow": "39daea9ab3573bbeb54312657e6ebca7551eb232",
    "joint": "1063be3ab3169c950752678a39a69ce70027b792",
    "plink-recorded": "6f9825bd9504f195e3887055dd1fde73ef1f40c6",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(url, path, checksum):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        partial = path.with_suffix(path.suffix + ".part")
        with urlopen(url, timeout=120) as source, partial.open("wb") as target:
            shutil.copyfileobj(source, target)
        if sha(partial) != checksum:
            raise RuntimeError(f"SHA256 mismatch for {url}")
        partial.replace(path)
    if sha(path) != checksum:
        raise RuntimeError(f"SHA256 mismatch for cached file {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--data-dir", type=Path, help="reuse an existing preparation cache")
    parser.add_argument("--profile", choices=("smoke", "standard", "full", "historical"), default="standard")
    parser.add_argument("--skip-install", action="store_true", help="use the current Python/R packages and installed bigQTL")
    parser.add_argument("--prepare-only", action="store_true", help="install software and format inputs, without running scans")
    args = parser.parse_args()
    if sys.version_info < (3, 12) or platform.system() != "Linux" or platform.machine() not in ("x86_64", "AMD64"):
        parser.error("The pinned executable/dependency workflow requires Linux x86_64 and Python >=3.12")
    if not shutil.which("Rscript") or not shutil.which("R"):
        parser.error("Install R >=4.2 and put R/Rscript on PATH; see the vignette's OS prerequisites")
    work = args.work_dir.resolve()
    data = (args.data_dir or work / "data").resolve()
    tools = work / "tools"
    rlib = work / "r-library"
    rlib.mkdir(parents=True, exist_ok=True)
    out = work / "results" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out.mkdir(parents=True)
    env = dict(os.environ)
    if not args.skip_install:
        # A caller's PYTHONPATH must not make pip mistake external packages
        # for packages installed in the new virtual environment.
        env.pop("PYTHONPATH", None)
        env.pop("PYTHONHOME", None)
    env.update(dict.fromkeys(("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                             "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "ARROW_NUM_THREADS",
                             "R_DATATABLE_NUM_THREADS"), "1"))
    # R_LIBS_USER keeps shared dependencies visible when cross-library runners
    # set R_LIBS to an archived bigQTL installation in a child process.
    env["R_LIBS_USER"] = str(rlib) + (os.pathsep + env["R_LIBS_USER"] if env.get("R_LIBS_USER") else "")
    env["R_LIBS"] = str(rlib) + (os.pathsep + env["R_LIBS"] if env.get("R_LIBS") else "")
    manifest = dict(profile=args.profile, source_head=subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        source_status=subprocess.check_output(["git", "status", "--short"], cwd=ROOT, text=True),
        host=platform.platform(), python=sys.version, data_dir=str(data),
        scripts={p.name: sha(p) for p in (ROOT / "benchmarks").iterdir()
                 if p.suffix in (".py", ".R")}, steps=[])

    def save():
        (out / "workflow.json").write_text(json.dumps(manifest, indent=2) + "\n")

    def run(label, command, overrides=None, cwd=ROOT):
        log = out / f"{len(manifest['steps']) + 1:02d}-{label}.log"
        command = [str(x) for x in command]
        settings = {**env, **(overrides or {})}
        step = dict(label=label, command=command, cwd=str(cwd), log=str(log),
                    settings={k: v for k, v in settings.items()
                              if k.startswith(("BIGQTL_", "R_LIBS")) or k in ("FASTQTL_BIN", "PATH")})
        manifest["steps"].append(step)
        save()
        print(f"{label}: {log}", flush=True)
        with log.open("w") as stream:
            status = subprocess.run(command, cwd=cwd, env=settings, stdout=stream, stderr=subprocess.STDOUT).returncode
        step["exit_status"] = status
        save()
        if status:
            raise RuntimeError(f"{label} failed; inspect {log}\n" + "\n".join(log.read_text().splitlines()[-15:]))

    save()
    python = Path(sys.executable)
    if not args.skip_install:
        run("python-venv", [python, "-m", "venv", work / "python"])
        python = work / "python/bin/python"
        run("python-dependencies", [python, "-m", "pip", "install", "numpy==2.5.5", "pgenlib==0.95.2"])
        run("r-dependencies", ["Rscript", ROOT / "benchmarks/install_validation_deps.R", rlib])
        run("install-bigqtl", ["R", "CMD", "INSTALL", "--no-docs", "--library=" + str(rlib), ROOT])
    run("python-versions", [python, "-c", "import numpy,pgenlib,importlib.metadata as m; print({x:m.version(x) for x in ('numpy','pgenlib')})"])
    run("r-versions", ["Rscript", "-e", 'stopifnot(getRversion() >= "4.2", arrow::arrow_with_parquet()); library(bigQTL); print(sessionInfo())'])
    current_lib = Path(subprocess.check_output(
        ["Rscript", "-e", 'cat(dirname(find.package("bigQTL")))'], env=env, text=True))
    manifest["current_library"] = str(current_lib)
    manifest["current_library_sha256"] = sha(current_lib / "bigQTL/libs/bigQTL.so")
    for name, (source, checksum) in TOOLS.items():
        download(f"https://raw.githubusercontent.com/francois-a/fastqtl/{FASTQTL}/{source}", tools / name, checksum)
        (tools / name).chmod(0o755)
    download(PLINK_URL, tools / "plink2.zip", PLINK_ZIP_SHA)
    if not (tools / "plink2").exists():
        with zipfile.ZipFile(tools / "plink2.zip") as archive:
            (tools / "plink2").write_bytes(archive.read("plink2"))
    if sha(tools / "plink2") != PLINK_SHA:
        raise RuntimeError("PLINK 2 executable SHA256 mismatch")
    (tools / "plink2").chmod(0o755)
    env["PATH"] = str(tools) + os.pathsep + env["PATH"]
    env["FASTQTL_BIN"] = str(tools / "fastQTL.static")
    manifest["tool_sha256"] = {x: sha(tools / x) for x in (*TOOLS, "plink2")}
    run("plink-version", [tools / "plink2", "--version"])
    run("prepare-eight", [python, ROOT / "benchmarks/prepare_geuvadis.py", data, "--reference"])
    panel = data / "genes-8-window-1000000"
    if args.profile in ("full", "historical"):
        run("prepare-chr18", [python, ROOT / "benchmarks/prepare_geuvadis.py", data, "--genes", "301"])
    if args.prepare_only:
        print(f"Prepared inputs: {panel}\nSoftware and logs: {out}")
        return

    repeats = "1" if args.profile == "smoke" else "5"
    perms = "32" if args.profile == "smoke" else "1000"
    env.update(BIGQTL_BENCH_THREADS="1", BIGQTL_BENCH_MAP_DOSAGES="1",
               BIGQTL_BENCH_NOMINAL_ONLY="0", BIGQTL_BENCH_PROFILE_METHOD="",
               BIGQTL_BENCH_PROFILE_OUTPUT="", BIGQTL_BENCH_RPROF_FILE="",
               BIGQTL_BENCH_REPEATS=repeats, BIGQTL_BENCH_PERMUTATIONS=perms,
               BIGQTL_PLINK_REPEATS="1" if args.profile == "smoke" else "3",
               BIGQTL_PLINK_PERMUTATIONS=perms, BIGQTL_JOINT_REPEATS="3")
    run("fastqtl-nominal-agreement", ["Rscript", ROOT / "benchmarks/compare_fastqtl_current.R",
                                      panel, tools / "fastQTL.static", out / "fastqtl-nominal"])
    methods = "native_nominal_memory,native_nominal_parquet,current_nominal_parquet,fastqtl_nominal_cli,native_permutation_memory,fastqtl_permutation_cli"
    run("fastqtl-timings", ["Rscript", ROOT / "benchmarks/run_geuvadis.R", panel],
        dict(BIGQTL_BENCH_METHODS=methods, BIGQTL_BENCH_OUTPUT=str(out / "fastqtl-timings")))
    pfile = data / "assets/GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18"
    run("plink-comparison", ["Rscript", ROOT / "benchmarks/run_plink_geuvadis.R",
                              panel, pfile, tools / "plink2", out / "plink"])
    run("plink-input-dosages", [python, ROOT / "benchmarks/check_plink_dosages.py",
                               panel, out / "plink/panel", out / "plink-dosages.json"])

    def joint(cache, leads, target, legacy, native):
        command = ["Rscript", ROOT / "benchmarks/run_joint_geuvadis.R", cache, leads, target, legacy]
        run(target.name + "-screen", command)
        run(target.name + "-timings", [*command, native])

    if args.profile == "full":
        cache = data / "genes-301-window-1000000"
        run("chr18-nominal", ["Rscript", ROOT / "benchmarks/run_geuvadis.R", cache],
            dict(FASTQTL_BIN="", BIGQTL_BENCH_NOMINAL_ONLY="1", BIGQTL_BENCH_REPEATS="3",
                 BIGQTL_BENCH_METHODS="native_nominal_memory,native_nominal_parquet,current_nominal_parquet",
                 BIGQTL_BENCH_OUTPUT=str(out / "chr18-nominal")))
        leads = out / "chr18-nominal/native_nominal_parquet-1/fastqtl/lead.parquet"
        joint(cache, leads, out / "joint-current", current_lib, current_lib)

    if args.profile == "historical":
        # Full source snapshots in isolated libraries, never switch this checkout.
        sources = {}
        libs = {}
        for name, commit in ARCHIVES.items():
            source = work / "sources" / commit
            if not source.exists():
                staging = source.with_name(commit + ".partial")
                if staging.exists():
                    shutil.rmtree(staging)
                staging.mkdir(parents=True)
                archive_path = work / "sources" / (commit + ".tar")
                run("archive-" + name, ["git", "archive", "--format=tar", "--output=" + str(archive_path), commit])
                with tarfile.open(archive_path) as archive:
                    archive.extractall(staging, filter="data")
                staging.rename(source)
                archive_path.unlink()
            sources[name] = source
            if name.endswith("harness"):
                continue
            lib = work / "archive-libraries" / commit
            lib.mkdir(parents=True, exist_ok=True)
            libs[name] = lib
            run("install-" + name, ["R", "CMD", "INSTALL", "--no-docs", "--library=" + str(lib), source])
        manifest["archived_builds"] = ARCHIVES
        for name in ("initial", "univlinreg"):
            # Use the matching harness for the old field names and output API.
            run("historical-fastqtl-" + name, ["Rscript", sources[name + "-harness"] / "benchmarks/run_geuvadis.R", panel],
                dict(R_LIBS=str(libs[name]), BIGQTL_BENCH_METHODS=""))
        arrow_out = out / "historical-arrow"
        run("historical-arrow", [python, ROOT / "benchmarks/run_arrow_output.py",
                                 data / "genes-301-window-1000000", "--old-library", libs["pre-arrow"],
                                 "--new-library", libs["arrow"], "--rscript", shutil.which("Rscript"),
                                 "--work-dir", arrow_out, "--report", out / "historical-arrow.json"])
        joint(data / "genes-301-window-1000000", arrow_out / "1-old_native/profile/fastqtl/lead.parquet",
              out / "joint-historical", libs["arrow"], libs["joint"])
        run("historical-fastqtl-nominal", ["Rscript", ROOT / "benchmarks/compare_fastqtl_current.R",
                                          panel, tools / "fastQTL.static", out / "fastqtl-nominal-historical"],
            dict(R_LIBS=str(libs["plink-recorded"])))
        run("historical-plink", ["Rscript", ROOT / "benchmarks/run_plink_geuvadis.R",
                                 panel, pfile, tools / "plink2", out / "plink-historical"],
            dict(R_LIBS=str(libs["plink-recorded"])))
    save()
    print(f"Finished. Reports, full paired statistics and numbered logs: {out}")


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, OSError, subprocess.SubprocessError) as error:
        sys.exit(str(error))
