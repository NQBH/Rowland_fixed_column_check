"""Run the C++ ports and the Python programs, compare their results and time both.

Run from the repository root after building the C++ programs (see cpp/Makefile):

    python -B cpp/benchmark.py --output-dir benchmark

The C++ row lines must equal the Python row lines, and the TeX tables rendered from
the C++ counts must have the reference SHA-256 digests in expected_sha256.json.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import time

CPP = Path(__file__).resolve().parent
ROOT = CPP.parent
sys.path.insert(0, str(ROOT))
from reporting import render_table  # noqa: E402  (same renderer as the Python programs)

PAIRS = [("verify_rowland.py", "verify_rowland", 1), ("verify_sec3.py", "verify_sec3", 2),
         ("verify_local.py", "verify_local", 3), ("verify_extrema.py", "verify_extrema", None)]
ROW = re.compile(r"^SM(\d)\.(\d+): ([\d,]+) cases, (\d+) failures$")


def timed(cmd, env=None):
    start = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, env=env)
    return time.perf_counter() - start, res


def result_lines(text):
    """Row lines and extrema summary lines, the part both versions must agree on."""
    return [l for l in text.splitlines()
            if ROW.match(l) or l.startswith(("Equality totals", "Local extrema:"))]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--output-dir", type=Path, default=Path("benchmark"))
    ap.add_argument("--skip-python", action="store_true", help="time only the C++ programs")
    ap.add_argument("--repeat", type=int, default=3, help="C++ timing repetitions (best is kept)")
    args = ap.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    specs = json.loads((ROOT / "table_rows.json").read_text(encoding="utf-8"))
    expected = json.loads((ROOT / "expected_sha256.json").read_text(encoding="utf-8"))["fragments"]
    threads = os.cpu_count() or 1
    report, failures = [], 0
    log = []
    for py, exe, table in PAIRS:
        binary = CPP / exe
        if not binary.exists():
            sys.exit(f"{binary} not found; build it first with make -C cpp")
        times = {}
        for label, nthreads in (("1 thread", 1), (f"{threads} threads", threads)):
            env = dict(os.environ, RC_THREADS=str(nthreads))
            best = None
            for _ in range(args.repeat):
                t, res = timed([str(binary)], env)
                if res.returncode:
                    sys.exit(f"{exe} failed:\n{res.stdout}{res.stderr}")
                best = t if best is None else min(best, t)
            times[label] = best
            cpp_lines = result_lines(res.stdout)
        log += [f"# {exe}"] + res.stdout.splitlines()
        if table is not None:
            rows = {}
            for line in cpp_lines:
                m = ROW.match(line)
                rows[int(m[2])] = {"cases": int(m[3].replace(",", "")), "failures": int(m[4])}
            spec = specs[str(table)]["rows"]
            for i, s in enumerate(spec, start=1):
                if rows[i]["cases"] != s["expected_cases"] or rows[i]["failures"]:
                    failures += 1
                    print(f"SM{table}.{i}: unexpected C++ result {rows[i]}")
            fragment = render_table(spec, rows).encode("utf-8")
            name = f"table_SM{table}.tex"
            (out / f"cpp_{name}").write_bytes(fragment)
            if hashlib.sha256(fragment).hexdigest() != expected[name]:
                failures += 1
                print(f"{name}: C++ table digest differs from expected_sha256.json")
        py_time = None
        if not args.skip_python:
            py_out = out / "python"
            py_out.mkdir(exist_ok=True)
            py_time, res = timed([sys.executable, "-B", str(ROOT / py), "--output-dir", str(py_out)])
            if res.returncode:
                sys.exit(f"{py} failed:\n{res.stdout}{res.stderr}")
            if result_lines(res.stdout) != cpp_lines:
                failures += 1
                print(f"{py} and {exe} print different results")
        report.append((exe, py_time, times["1 thread"], times[f"{threads} threads"]))
    (out / "cpp_run.log").write_text("\n".join(log) + "\n", encoding="utf-8")
    lines = [f"Python {platform.python_version()}; {platform.machine()}, {threads} logical CPUs",
             f"{'program':<16}{'Python s':>10}{'C++ 1 thr s':>13}{'C++ ' + str(threads) + ' thr s':>13}"
             f"{'speedup 1':>11}{'speedup ' + str(threads):>11}"]
    tot = [0.0, 0.0, 0.0]
    for exe, pt, t1, tn in report:
        tot = [tot[0] + (pt or 0), tot[1] + t1, tot[2] + tn]
        sp = (f"{pt / t1:>11.0f}{pt / tn:>11.0f}" if pt else "")
        lines.append(f"{exe:<16}{(pt or 0):>10.3f}{t1:>13.3f}{tn:>13.3f}{sp}")
    sp = f"{tot[0] / tot[1]:>11.0f}{tot[0] / tot[2]:>11.0f}" if tot[0] else ""
    lines.append(f"{'total':<16}{tot[0]:>10.3f}{tot[1]:>13.3f}{tot[2]:>13.3f}{sp}")
    lines.append("results: identical" if not failures else f"results: {failures} MISMATCHES")
    text = "\n".join(lines) + "\n"
    (out / "benchmark.txt").write_text(text, encoding="utf-8")
    print(text, end="")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
