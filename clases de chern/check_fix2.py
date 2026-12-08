"""
check_fix2.py — Verify the get_line_at_cell fix finds the missing singularity
at (0,-1) in cone 3, then re-validate P2, F0, and the problem surface.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time
sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np
from betti_general import build_fan_from_rays, build_bundle, compute_betti
from betti_helpers import compute_E_intersection
from singularity_enum import enumerate_same_cone_configs, get_line_at_cell

# --- Part 1: verify the missing candidate is now found ---
rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
fan, D_in_basis, int_matrix = build_fan_from_rays(rays)

A_vals = (0, 0, -2, -2)
deltas = (1, 1, 1, 2)
L = [np.array([[1.0, float(i)]]) for i in range(4)]
lines = [L[0], L[1], L[2], L[0]]  # rays 0 and 3 SHARE L0
bundle = build_bundle(fan, A_vals, deltas, lines)

cone_idx = 3
r1, r2 = fan.cones[cone_idx]
filt1 = bundle.filtrations[r1]
filt2 = bundle.filtrations[r2]

print("PART 1: cone 3 singularity enumeration")
print(f"  Cone 3 = rays ({r1},{r2}); ray{r1} line = {lines[r1][0].tolist()}, "
      f"ray{r2} line = {lines[r2][0].tolist()}")
print(f"  (These are the SAME line, so labels must agree)")
print()

print("  Line labels at the relevant neighbors:")
for cell in [(1, -1), (0, 0), (0, -1)]:
    lbl = get_line_at_cell(filt1, filt2, cell[0], cell[1])
    print(f"    cell {cell}: label = {lbl}")
print()

configs = enumerate_same_cone_configs(bundle, cone_idx, 1)
print(f"  enumerate_same_cone_configs(cone=3, d=1) -> {len(configs)} configs")
for pos, nf in configs:
    print(f"    positions={pos}, n_free={nf}")
found = {p for pos, _ in configs for p in pos}
print(f"  (0,-1) found: {(0, -1) in found}")
print()


# --- Part 2: re-validate ---
def run(name, rays_, H, c1, c2, max_delta=10):
    old = sys.stdout
    sys.stdout = io.StringIO()
    t0 = time.time()
    try:
        betti = compute_betti(rays_, H, c1, c2, max_delta)
    except Exception as ex:
        sys.stdout = old
        print(f"  {name}: ERROR {ex}")
        return
    sys.stdout = old
    el = time.time() - t0
    if not betti:
        print(f"  {name}: EMPTY [{el:.1f}s]")
        return
    keys = sorted(betti)
    terms = [f"{betti[k]}t^{k}" if k else str(betti[k]) for k in keys]
    mx = keys[-1]
    pal = all(betti.get(k, 0) == betti.get(mx - k, 0) for k in keys)
    print(f"  {name}: P_t = {' + '.join(terms)}  chi={sum(betti.values())} "
          f"{'PAL' if pal else '*** NOT PAL ***'} [{el:.1f}s]")


print("PART 2: validation")
print("  -- P2, c1=[1], H=[1] --")
for c2 in (1, 2, 3):
    run(f"P2 c2={c2}", [(1, 0), (0, 1), (-1, -1)], [1], [1], c2)

print("  -- F0, c1=[1,0], H=[1,1] --")
for c2 in (1, 2):
    run(f"F0 c2={c2}", [(1, 0), (0, 1), (-1, 0), (0, -1)], [1, 1], [1, 0], c2)

print("  -- F1 standard, c1=[0,1], H=[1,2] --")
for c2 in (1, 2):
    run(f"F1 c2={c2}", [(1, 0), (0, 1), (-1, 1), (0, -1)], [1, 2], [0, 1], c2)

print("  -- problem surface, c1=[1,1], H=[8,7] --")
run("problem c2=3", rays, [8, 7], [1, 1], 3, max_delta=12)
