"""
debug_cone3_sing.py — Check what singularities enumerate_same_cone_configs
finds for cone 3 of VB A=(0,0,-2,-2), D=(1,1,1,2) on this surface.

Show candidates, min_cost, and which ones pass the staircase + line check.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np
from betti_general import build_fan_from_rays, build_bundle
from toric_stability import KlyachkoFiltration, KlyachkoBundle
from betti_helpers import compute_E_intersection, m_from_E_intersection
from singularity_enum import enumerate_same_cone_configs, is_valid_staircase

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
fan, D_in_basis, int_matrix = build_fan_from_rays(rays)

# VB: A=(0,0,-2,-2), D=(1,1,1,2), pattern=(frozenset({0,3}), frozenset({1}), frozenset({2}))
A_vals = (0, 0, -2, -2)
deltas = (1, 1, 1, 2)
L = [np.array([[1.0, float(i)]]) for i in range(4)]
lines = [L[0], L[1], L[2], L[0]]  # {0,3} share L0

bundle = build_bundle(fan, A_vals, deltas, lines)

# Focus on cone 3
cone_idx = 3
r1, r2 = fan.cones[cone_idx]
print(f"Cone {cone_idx}: rays ({r1},{r2}) = {rays[r1]}, {rays[r2]}")
print()

# E-intersection table for cone 3
E_int = compute_E_intersection(bundle, cone_idx, padding=3)

# Show the table
nonzero = [(i,j) for (i,j), v in E_int.items() if v > 0]
i_min = min(i for i,j in nonzero)
i_max = max(i for i,j in nonzero)
j_min = min(j for i,j in nonzero)
j_max = max(j for i,j in nonzero)

print(f"E-table for cone {cone_idx} (i={i_min}..{i_max}, j={j_min}..{j_max}):")
header = "     " + "".join(f"{j:4d}" for j in range(j_min, j_max+1))
print(header)
for i in range(i_min, i_max+1):
    row = f"i={i:2d} " + "".join(f"{E_int.get((i,j),0):4d}" for j in range(j_min, j_max+1))
    print(row)
print()

# Now show ALL cells with value >= 1 (potential candidates)
print("All cells with value >= 1:")
for (i,j), v in sorted(E_int.items()):
    if v >= 1:
        # For each, compute what happens if we reduce it
        E_mod = dict(E_int)
        E_mod[(i,j)] -= 1
        valid = is_valid_staircase(E_mod)
        print(f"  ({i:2d},{j:2d}): val={v}, reduce to {v-1}, staircase valid={valid}")
print()

# Run enumerate_same_cone_configs with d=1
print(f"enumerate_same_cone_configs(bundle, cone={cone_idx}, d=1):")
configs = enumerate_same_cone_configs(bundle, cone_idx, 1)
print(f"  Found {len(configs)} configs:")
for pos, nf in configs:
    print(f"    positions={pos}, n_free={nf}")
print()

# Now check: which cells pass staircase but are NOT found?
print("Cells that pass staircase when reduced but are NOT in configs:")
found_positions = set(pos for pos_tuple, _ in configs for pos in [pos_tuple] if len(pos_tuple) == 1)
# Actually positions are tuples of (i,j) pairs
found_cells = set()
for pos_tuple, _ in configs:
    for p in pos_tuple:
        found_cells.add(p)

for (i,j), v in sorted(E_int.items()):
    if v >= 1:
        E_mod = dict(E_int)
        E_mod[(i,j)] -= 1
        valid = is_valid_staircase(E_mod)
        if valid and (i,j) not in found_cells:
            print(f"  *** MISSING: ({i},{j}) val={v}→{v-1}, staircase OK but not in results!")
