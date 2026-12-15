Supplementary code for
"Rowland's second conjecture and the arithmetic of fixed columns
 in Pascal's triangle"
by Nguyen Quan Ba Hong
Laboratory of Applied Mathematics and Intelligent Computing (LAMIC)
School of Technology (SoT)
University of Management and Technology, Ho Chi Minh City (UMT HCMC)
No. 2, 60CL Street, Quarter 19, Cat Lai Ward, Thu Duc City,
Ho Chi Minh City 700000, Vietnam

Repository: https://github.com/NQBH/Rowland_fixed_column_check

======================================================================
1. What this repository contains
======================================================================

These programs reproduce every finite comparison reported in the
supplementary material of the article (Tables SM1, SM2 and SM3, and the
prefix-extremum check described in Section SM3), and the programs named
in the paragraph "The range of delta" of the supplement (folder
extra_checks/, Section 8). Each table row counts
the comparisons made on a stated finite domain. A row passes only if
every comparison agrees and the number of cases equals the number in
table_rows.json.

  README.txt             This file
  CONTENTS.txt           Inventory
  LICENSE                MIT License
  CITATION.cff           Citation data for this repository
  .gitignore             Excludes environments, caches and run outputs
  requirements.txt       Pinned NumPy dependency
  run_checks.py          Driver: runs all checks in sequence
  reporting.py           Row guards, TeX output and JSON records
  table_rows.json        Table labels and expected case counts
  expected_sha256.json   Reference SHA-256 digests of the TeX tables
  verify_rowland.py      Table SM1: Rowland's classes, residues, orders,
                         local borrows
  verify_sec3.py         Table SM2: local densities and least periods
  verify_local.py        Table SM3: local bounds and initial segments
  verify_extrema.py      Additional exact checks of local bounds and
                         prefix extrema
  cpp/                   C++26 ports of the four programs, a Makefile
                         and a benchmark script (see Section 7)
  reference_output/      Output of complete runs (see Sections 5, 7)
  extra_checks/          Range of delta, threshold cutoff and prefix
                         equality checks, with reference output
                         (see Section 8)

A case may group several predicates. Auxiliary checks are counted
separately from the table rows.

======================================================================
2. Requirements
======================================================================

  - A 64-bit system with Python 3 (tested with CPython 3.12.16 and
    3.13.18).
  - NumPy, pinned in requirements.txt to 2.3.5.
  - No SciPy, no external data, no network access.

======================================================================
3. Running the checks
======================================================================

Run these commands from the repository directory.

Linux or macOS:

  python3 -m venv .venv
  . .venv/bin/activate
  python -m pip install -r requirements.txt
  python -B run_checks.py --output-dir results

Windows: use .venv\Scripts\python.exe in place of python.

To run only one table, for example Table SM1:

  python -B run_checks.py --tables 1 --output-dir results

Notes:
  - Use a fresh output directory for each run. Relative output paths are
    resolved against the directory you run from.
  - Do not use Python's isolated mode (python -I). It removes the script
    directory from the import path, so run_checks.py cannot import
    reporting.py.
  - The driver runs each checker in a separate process. It stops with a
    nonzero exit code on a failed comparison, a missing row, a changed
    case count or an unexpected TeX digest.

======================================================================
4. What a run writes
======================================================================

For each table N = 1, 2, 3 the output directory receives:

  table_SMN.tex   the TeX fragment of the table in the supplement
  table_SMN.json  row counts, auxiliary guards, software versions,
                  SHA-256 digests of the program, reporting.py,
                  table_rows.json and expected_sha256.json, and the
                  digest of the TeX fragment

verify_extrema.py writes extrema.json.

The TeX digests are compared with expected_sha256.json. They guard
against drift between the code and the published tables. They are not
independent evidence for any mathematical statement.

======================================================================
5. Expected results
======================================================================

A complete run prints one line per row. Every row must report
0 failures with these case counts:

  SM1.1        90,000     SM2.1   27,875,823     SM3.1      6,846
  SM1.2    16,605,672     SM2.2        2,384     SM3.2  2,747,744
  SM1.3         7,500     SM2.3        2,163
  SM1.4       236,192     SM2.4        1,471
  SM1.5     2,420,000     SM2.5        2,211
  SM1.6       552,551     SM2.6          355
  SM1.7       333,200     SM2.7      106,910
  SM1.8        66,334     SM2.8      110,410

verify_extrema.py reports 12,058 prefixes in 96 column-prime pairs,
product bounds for 59 columns and equality totals 84 60 47 40 4.
Each checker must end with exit 0.

Recorded runs:
  - Author's environment: Linux, CPython 3.12.16, NumPy 2.3.5.
  - Independent rerun on 13 December 2026: Linux, CPython 3.13.18,
    NumPy 2.5.3. Every case count and all three TeX digests were
    reproduced; the full run took about 85 seconds on one core.
    Its output is in reference_output/ (run.log, table_SM*.tex,
    extrema.json). The C++ log and timing are cpp_run.log and
    benchmark.txt there.

======================================================================
6. Coverage
======================================================================

  - SM1 compares a literal floor sum with digit insertion, computes
    residues by Pascal's recurrence, evaluates the correction directly
    by rational arithmetic on the stated subdomain, and compares capped
    borrow counts with subtraction. Checking periodic predicates over
    one period does not make the unnormalized remainder periodic.
  - SM2 checks shifts of the residue, divisibility-indicator and order
    arrays for columns 2 through 60. An additional guard compares the
    individual level periods for all 260 divisor cases. Local
    distribution comparisons use exact fractions. A separate formula
    check uses floating-point logarithms.
  - SM3 tests the local bounds with the cofactor digit product,
    elementary bounds on the prefix deficit, monotonicity and one-digit
    association. The sharper statements have separate checks.
  - verify_extrema.py computes the witness indicator with exact binomial
    coefficients on one local period for every prime factor of columns
    2 through 60. It checks every initial segment and both extremizers,
    then the refined local density bounds, the product bounds and the
    intermediate cap with their equality cases. The product check
    multiplies local masses using the proved CRT factorization; it does
    not enumerate the global period.

Read the domains in table_rows.json together with the prose of the
supplement. A finite comparison cannot certify an all-input or
asymptotic statement; the proofs are in the article.

======================================================================
7. C++26 versions (folder cpp/)
======================================================================

Each of the four Python programs has a C++26 port in cpp/. A port checks
the same statements on the same domains, prints the same row lines and
exits with a nonzero code on a failed comparison or a changed case
count. Exact fractions use GMP (mpq_class). The one formula check that
uses floating-point logarithms in Python uses them in C++ as well.

Where the method differs from the Python program:
  - SM1 row 5 and verify_extrema compute binomial coefficients modulo q
    or p^a by Pascal's recurrence, not by exact binomials.
  - SM2 row 8 counts Robbins' row with the recurrence
    binom(n,k) = binom(n,k-1)(n-k+1)/k in exact integers.
  - SM3 row 2 multiplies the inequalities in alpha = |S|/Q by Q > 0
    and compares integers.
  - The large loops are split over threads. RC_THREADS=N sets the
    number of threads; the counts do not depend on it.

The ports follow the same algorithms as the Python programs. Their
agreement checks the implementation, not the method. The Python
programs remain the reference for the published tables.

Requirements: GCC 14 or later, or Clang 18 or later with libstdc++ 14,
and GMP with its C++ interface (Debian/Ubuntu: libgmp-dev; macOS: brew
install gmp).

Build and run:

  make -C cpp                    (or make -C cpp CXX=g++-14)
  make -C cpp check

The default flags include -march=native. For a binary that runs on other
machines, build with make -C cpp CXXFLAGS='-std=c++26 -O3'.

Compare and time both versions (needs the Python requirements too):

  python -B cpp/benchmark.py --output-dir benchmark

This runs each C++ program with one thread and with all threads (best of
three) and each Python program once. It checks that both versions print
identical results and that the TeX tables rendered from the C++ counts
have the digests in expected_sha256.json. It writes benchmark.txt.

Reference timing on 15 December 2026 (g++ 14.2, -O3 -march=native,
Intel Xeon 2.30 GHz, wall-clock seconds):

  Python 3.13.18; x86_64, 4 logical CPUs
  program           Python s  C++ 1 thr s  C++ 4 thr s  speedup 1  speedup 4
  verify_rowland      47.877        0.892        0.278         54        172
  verify_sec3         25.854        0.712        0.337         36         77
  verify_local         8.070        0.086        0.027         94        299
  verify_extrema       0.043        0.003        0.002         17         19
  total               81.844        1.693        0.644         48        127
  results: identical

======================================================================
8. Further checks (folder extra_checks/)
======================================================================

These programs support the paragraph "The range of delta" in the
supplement. They use only the Python standard library. Run them from
inside extra_checks/, because they import delta_scan.py and
sharp_checks_lib.py from that folder:

  cd extra_checks
  python3 delta_scan2.py 1000000 > delta_scan2_1e6.txt
  python3 sharp_checks.py        > sharp_checks.txt
  python3 sharp_checks2.py 1000000 > sharp_checks2_1e6.txt
  python3 open1_families.py      > open1_families.txt

  delta_scan.py        Library: exact or floating-point local failure
                       densities alpha_p(m) by the borrow chain, and
                       delta(m) = prod_p (1 - alpha_p(m))
  delta_scan2.py       Floating-point scan of delta(m), 3 <= m <= N
  sharp_checks_lib.py  Library: borrow counts and base-p lengths
  sharp_checks.py      Least period p^(b+l-1) of the threshold-b
                       indicator (507 cases), the floor identity for
                       m = 2 mod 4, the three-term prefix bound, and
                       further exact comparisons; exact arithmetic
  sharp_checks2.py     Equality set of the three-term prefix bound
                       (131,958 prefixes) and the exact values of the
                       eight smallest delta(m), 3 <= m <= N
  open1_families.py    delta(m) on about 1.7 million indices of special
                       shapes (primorials, Giuga numbers, products of
                       few primes, seeded random smooth numbers)

Expected results (reference_output/ in that folder): the least value is
delta = 7/12, at m = 6 and m = 12 only; the next value is 65/108 at
m = 36; sharp_checks.py ends with "TOTAL FAILURES 0"; sharp_checks2.py
reports 0 mismatches. On the machine of Section 7 the four runs took
37 s, 42 s, 37 s and 6 s with Python 3.13.18. A rerun on 15 December
2026 reproduced all four reference files byte for byte.

These checks are finite. They support the conjectured value
inf delta(m) = 7/12 stated as a remark in the article; they do not
prove it.

======================================================================
9. Citation and license
======================================================================

If you use this code, please cite the article. CITATION.cff gives the
citation data for this repository.

Released under the MIT License; see LICENSE.
