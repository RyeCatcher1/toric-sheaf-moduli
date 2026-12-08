"""
debug_cone3_missing.py — Why is (0,-1) not found by enumerate_same_cone_configs?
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
from betti_helpers import compute_E_intersection
from singularity_enum import (
    enumerate_same_cone_configs, is_valid_staircase,
    check_line_inclusion, get_line_at_cell,
)

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
fan, D_in_basis, int_matrix = build_fan_from_rays(rays)

A_vals = (0, 0, -2, -2)
deltas = (1, 1, 1, 2)
L = [np.array([[1.0, float(i)]]) for i in range(4)]
lines = [L[0], L[1], L[2], L[0]]
bundle = build_bundle(fan, A_vals, deltas, lines)

cone_idx = 3
r1, r2 = fan.cones[cone_idx]
filt1 = bundle.filtrations[r1]
filt2 = bundle.filtrations[r2]

E_int = compute_E_intersection(bundle, cone_idx, padding=3)

# Manually try reducing (0, -1)
cell = (0, -1)
E_mod = dict(E_int)
E_mod[cell] -= 1

print(f"Reducing cell {cell} from {E_int[cell]} to {E_mod[cell]}")
print(f"Staircase valid: {is_valid_staircase(E_mod)}")
print()

# Check line inclusion
positions = (cell,)
ok, n_free = check_line_inclusion(E_int, E_mod, filt1, filt2, positions)
print(f"check_line_inclusion result: ok={ok}, n_free={n_free}")
print()

# Show what get_line_at_cell returns for the neighbors
print("Line at cell analysis:")
print(f"  Original E_int at {cell} = {E_int[cell]} (was 2, reduced to 1 = this is a 2→1 cell)")
print()

# Check what lines the neighbors have
neighbors = [(cell[0]-1, cell[1]), (cell[0]+1, cell[1]),
             (cell[0], cell[1]-1), (cell[0], cell[1]+1)]
for n in neighbors:
    if E_mod.get(n, 0) == 1:
        line = get_line_at_cell(filt1, filt2, n[0], n[1])
        print(f"  Neighbor {n}: E_mod={E_mod.get(n,0)}, line={line}")

# Also check the candidate filtering in enumerate_same_cone_configs
print("\nCandidate filtering check for (0,-1):")
v = E_int[cell]
print(f"  value = {v}")

# min_chain_i
ci_count = 0
ci = cell[0] + 1
while E_int.get((ci, cell[1]), 0) >= v:
    ci_count += 1
    ci += 1
print(f"  min_chain_i = {ci_count} (cells below with val >= {v})")

# min_chain_j
cj_count = 0
cj = cell[1] + 1
while E_int.get((cell[0], cj), 0) >= v:
    cj_count += 1
    cj += 1
print(f"  min_chain_j = {cj_count} (cells right with val >= {v})")

min_cost = 1 + ci_count + cj_count
print(f"  min_cost = 1 + {ci_count} + {cj_count} = {min_cost}")
print(f"  d = 1, min_cost <= d? {min_cost <= 1}")
