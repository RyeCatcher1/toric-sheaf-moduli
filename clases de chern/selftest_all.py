"""
selftest_all.py -- run every self-test of the project and print one table.

    python selftest_all.py            # Python checks + the Macaulay2 package
    python selftest_all.py --no-m2    # Python checks only

Each check runs in its own process.  A check passes when it exits with 0 and
its output contains the expected text.  The Macaulay2 checks run if `M2` is
on the PATH (or, on Windows, inside WSL); otherwise they are reported as
skipped.

The first run is slower: the fixed-point enumerations are cached in
_loci_cache/ and reused afterwards.
"""
import argparse
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
M2_DIR = os.path.join(HERE, "m2")

# (what is checked, command, text that must appear in the output)
PY_CHECKS = [
    ("Klyachko filtrations, Chern classes, stability (50 tests)",
     ["-m", "pytest", "test_toric_stability.py", "-q", "-p", "no:cacheprovider"],
     "50 passed"),
    ("Fast Ext^1 / c2 / partitions / saturation == original code",
     ["-m", "pytest", "test_fast_arith.py", "-q", "-p", "no:cacheprovider"],
     " passed"),
    ("Proven bound for max_delta, stopping modes",
     ["-m", "pytest", "test_effective_bound.py", "-q", "-p", "no:cacheprovider"],
     " passed"),
    ("(-K)^3 by Atiyah-Bott on known 3-folds (toric on rank-2 tori, Q, W)",
     ["-m", "pytest", "test_ab_volume.py", "-q", "-p", "no:cacheprovider"],
     " passed"),
    ("Klyachko's direct Chern formula vs. the product formula",
     ["fast_chern.py"], "ALL TESTS PASSED"),
    ("Numerical walls: fast (Fincke-Pohst) vs. brute force",
     ["numerical_walls_v2.py", "--selftest"], "ALL TESTS PASSED"),
    ("Exact chambers (rational simplex)",
     ["exact_chambers.py", "--selftest"], "SELFTEST: PASA"),
    ("Polygon spaces and Mbar_{0,n}",
     ["polygon_space.py"], "SELFTEST PASS"),
    ("GKM on P^3: forced graph, -K ample, (-K)^3 = 64",
     ["gkm_kx.py"], "(-K_M)^3 (Atiyah-Bott)  = 64"),
    ("Bialynicki-Birula assembly, worked example (V1-V4)",
     ["worked_example_bb.py"], "V4 palindromico               : PASA"),
    ("lambda(u) determinant bundles (tests A-D)",
     ["lambda_bundles.py", "--selftest"], "SELFTEST: PASA"),
    ("lambda(u) decides an ambiguous GKM graph",
     ["test_lambda_prune.py"], "DECIDIDO"),
    ("Normal degrees for positive-dimensional fixed loci",
     ["normal_degrees.py", "--selftest"], "SELFTEST:"),
    ("Rigid walls / Ellingsrud-Goettsche wall-crossing",
     ["test_rigid_walls.py", "--nmax", "6"], "\nOK"),
    ("Quickstart: M is V_7 (rho 2, index 2, (-K)^3 = 56)",
     ["quickstart.py"], "(-K_M)^3 = 56"),
]


def run(cmd, cwd):
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    t0 = time.time()
    p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True,
                       text=True, encoding="utf-8", errors="replace")
    return p.returncode, p.stdout + p.stderr, time.time() - t0


def m2_command():
    """How to call Macaulay2 here, or None."""
    if shutil.which("M2"):
        return ["M2"], M2_DIR
    if sys.platform == "win32" and shutil.which("wsl"):
        try:
            ok = subprocess.run(["wsl", "which", "M2"], capture_output=True,
                                timeout=60).returncode == 0
        except (OSError, subprocess.TimeoutExpired):
            ok = False
        if ok:
            return ["wsl", "--cd", M2_DIR, "M2"], M2_DIR
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-m2", action="store_true", help="skip the Macaulay2 checks")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="print the full output of failing checks")
    a = ap.parse_args()

    checks = [(name, [sys.executable] + args, HERE, want)
              for name, args, want in PY_CHECKS]
    m2 = None if a.no_m2 else m2_command()
    if m2:
        exe, cwd = m2
        checks.append(("Macaulay2 package: 5 TESTs + 192 checks against the Python",
                       exe + ["--script", "run_tests.m2"], cwd, "TODO PASA"))

    width = max(len(c[0]) for c in checks)
    failed = []
    t_all = time.time()
    for name, cmd, cwd, want in checks:
        print(f"  {name:<{width}}  ", end="", flush=True)
        code, out, dt = run(cmd, cwd)
        ok = code == 0 and want in out
        print(f"{'PASS' if ok else 'FAIL'}  {dt:5.1f}s", flush=True)
        if not ok:
            failed.append((name, code, out))

    if not m2:
        reason = ("--no-m2" if a.no_m2 else
                  "M2 not found on PATH" + (" or in WSL" if sys.platform == "win32" else ""))
        print(f"  {'Macaulay2 package':<{width}}  SKIP   ({reason})")

    print(f"\n{len(checks) - len(failed)}/{len(checks)} checks passed "
          f"in {time.time() - t_all:.0f}s")
    for name, code, out in failed:
        print(f"\n--- FAILED: {name}  (exit code {code})")
        lines = out.rstrip().splitlines()
        print("\n".join(lines if a.verbose else lines[-15:]))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
