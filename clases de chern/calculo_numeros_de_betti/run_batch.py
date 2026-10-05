"""Run betti.py for D=35, 39 sequentially with --save."""
import subprocess, sys, time, os

cwd = os.path.dirname(os.path.abspath(__file__))

for D in [35, 39]:
    print(f"\n{'='*70}")
    print(f"  Starting D={D}")
    print(f"{'='*70}")
    t0 = time.time()
    result = subprocess.run(
        [sys.executable, "betti.py", str(D), "--save"],
        cwd=cwd,
    )
    elapsed = time.time() - t0
    print(f"\n  D={D} finished in {elapsed:.0f}s (exit code {result.returncode})")
