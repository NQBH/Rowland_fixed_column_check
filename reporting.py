"""Write the finite comparison rows using the supplement's result and domain labels."""

import argparse
import hashlib
import json
from operator import index
from pathlib import Path
import platform
import sys

import numpy as np


ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "expected_sha256.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def output_parser(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--output-dir", type=Path, default=Path("results"),
                        help="directory for table TeX and JSON (default: ./results)")
    return parser


def render_table(specs, rows):
    """Format observed counts and their row descriptions for the supplement."""
    lines = [
        "% Generated from the finite comparisons by the accompanying verification program.",
        r"\begin{tabular}{@{}p{0.30\linewidth}p{0.39\linewidth}rr@{}}", r"\toprule",
        r"Result & Domain & Cases & Failures\\", r"\midrule",
    ]
    for number, spec in enumerate(specs, start=1):
        row = rows[number]
        cases = f"{row['cases']:,}".replace(",", "{,}")
        lines.append(f"{spec['heading']} & {cases} & {row['failures']}" + r"\\")
    lines.extend([r"\bottomrule", r"\end{tabular}"])
    return "\n".join(lines) + "\n"


class TableReport:
    def __init__(self, number):
        self.number = number
        self.output = output_parser(f"Reproduce Table SM{number}.").parse_args().output_dir
        self.output.mkdir(parents=True, exist_ok=True)
        spec_path = ROOT / "table_rows.json"
        spec = json.loads(spec_path.read_text(encoding="utf-8"))[str(number)]
        self.spec = spec["rows"]
        self.rows = {}
        self.guards = []
        self.tex = self.output / f"table_SM{number}.tex"
        self.json = self.output / f"table_SM{number}.json"
        self.info = {
            "table": f"SM{number}",
            "versions": {"python": platform.python_version(), "numpy": np.__version__},
            "input_sha256": {p.name: digest(p) for p in (
                ROOT / spec["program"], ROOT / "reporting.py", spec_path, REFERENCE
            )},
        }
        self.tex.unlink(missing_ok=True)
        self.write_status("running")

    def write_status(self, status, message=None):
        data = dict(self.info, status=status, rows=[self.rows[i] for i in sorted(self.rows)],
                    guards=self.guards)
        if message:
            data["message"] = message
        temp = self.json.with_suffix(".json.tmp")
        temp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
        temp.replace(self.json)

    def fail(self, message):
        self.write_status("failed", message)
        raise SystemExit(f"SM{self.number}: {message}")

    def guard(self, name, failures, cases=None):
        failures = index(failures)
        self.guards.append({"check": name, "failures": failures,
                            **({"cases": index(cases)} if cases is not None else {})})
        if failures != 0:
            self.fail(f"{name}: {failures} failures")

    def row(self, number, cases, failures):
        if number in self.rows or not 1 <= number <= len(self.spec):
            self.fail(f"unknown or repeated row {number}")
        cases, failures = index(cases), index(failures)
        self.rows[number] = {"row": number, "cases": cases, "failures": failures}
        print(f"SM{self.number}.{number}: {cases:,} cases, {failures} failures", flush=True)
        if failures != 0:
            self.fail(f"row {number} returned {failures} failures")
        expected = self.spec[number - 1]["expected_cases"]
        if cases != expected:
            self.fail(f"row {number}: observed {cases} cases, published domain count {expected}")

    def finish(self):
        if len(self.rows) != len(self.spec):
            self.fail("incomplete set of rows")
        fragment = render_table(self.spec, self.rows).encode("utf-8")
        observed = hashlib.sha256(fragment).hexdigest()
        expected = json.loads(REFERENCE.read_text(encoding="utf-8"))["fragments"][self.tex.name]
        if observed != expected:
            self.fail(f"{self.tex.name}: SHA-256 {observed}, expected {expected}")
        temp = self.tex.with_suffix(".tex.tmp")
        temp.write_bytes(fragment)
        temp.replace(self.tex)
        self.info["output_tex_sha256"] = observed
        self.write_status("passed")
