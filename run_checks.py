"""Reproduce the finite checks and prefix extremum check in the supplement."""

import json
import subprocess
import sys
import time

from reporting import ROOT, output_parser


def main():
    parser = output_parser(__doc__)
    parser.add_argument("--tables", nargs="+", type=int, choices=range(1, 4),
                        metavar="N", help="run only these finite-check tables (1 through 3)")
    args = parser.parse_args()
    specs = json.loads((ROOT / "table_rows.json").read_text(encoding="utf-8"))
    table_numbers = range(1, 4) if args.tables is None else dict.fromkeys(args.tables)
    programs = [specs[str(table)]["program"] for table in table_numbers]
    if args.tables is None:
        programs.append("verify_extrema.py")
    for program in programs:
        script = ROOT / program
        start = time.perf_counter()
        result = subprocess.run([sys.executable, str(script), "--output-dir", str(args.output_dir)])
        elapsed = time.perf_counter() - start
        print(f"{program}: exit {result.returncode}, {elapsed:.3f} s", flush=True)
        if result.returncode:
            return result.returncode if result.returncode > 0 else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
