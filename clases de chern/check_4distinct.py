"""
check_4distinct.py — Check if 4-distinct-lines pattern is being generated
and why it might be excluded for the non-palindromic case.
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

from betti_general import build_fan_from_rays
from fractions import Fraction
from itertools import product as iterproduct

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
H = [8, 7]
c1 = [1, 1]

fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e = len(rays); k = len(fan.pic_basis)

def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t

h_weights = [iv(H, D_in_basis[i]) for i in range(e)]
print(f"H.D_i = {h_weights}")  # [7, 8, 7, 1]
print(f"D_in_basis = {D_in_basis}")
print()

# Generate patterns for 4 active rays
def gen_pats(active):
    n = len(active)
    if n == 0: return [None]
    if n == 1: return ['single']
    def rgs(length):
        if length == 0: yield []; return
        def h(c, mx):
            if len(c) == length: yield list(c); return
            for v in range(mx+1): c.append(v); yield from h(c, max(mx, v+1)); c.pop()
        yield from h([], 0)
    res = []
    for rg in rgs(n):
        gr = {}
        for idx, val in enumerate(rg): gr.setdefault(val, []).append(active[idx])
        res.append(tuple(frozenset(g) for g in gr.values()))
    return res

active = [0, 1, 2, 3]
pats = gen_pats(active)
print(f"All patterns for 4 active rays: {len(pats)}")
for p in pats:
    n_groups = len(p)
    print(f"  {n_groups} groups: {p}")
print()

# Now check: for VBs with c2=3, which deltas have all 4 active and pass c1 constraint?
print("Checking delta combos with all 4 rays active that give integer A_vals:")
print("(Using same logic as search_stable)")
print()

found_4active = []
for deltas in iterproduct(*([range(1, 13)] * e)):  # all > 0 means all active
    # Solve for A_vals: gauge A1=A2=0
    A_vals = [0, 0] + [0] * (e - 2)
    valid = True
    for j in range(k):
        num = -(c1[j] + deltas[0] * D_in_basis[0][j] + deltas[1] * D_in_basis[1][j] + deltas[j + 2])
        if num % 2 != 0:
            valid = False
            break
        A_vals[j + 2] = num // 2
    if not valid:
        continue

    # Check stability for 4-distinct pattern
    pat_4 = (frozenset({0}), frozenset({1}), frozenset({2}), frozenset({3}))
    weighted = [h_weights[i] * deltas[i] for i in range(e)]
    total = sum(weighted)
    stable = True
    for g in pat_4:
        if 2 * sum(weighted[i] for i in g) >= total:
            stable = False
            break
    
    if not stable:
        continue

    # Compute c2
    # Just check a few to understand the pattern
    found_4active.append((deltas, tuple(A_vals)))
    if len(found_4active) <= 20:
        print(f"  d={deltas} A={A_vals} total_wt={total} stable=True")

print(f"\nTotal 4-active stable combos found: {len(found_4active)}")
print()

# Now compute c2 for the first few
from betti_general import search_stable
# Actually let's just check: does the search find ANY 4-group patterns?
print("Running search_stable and filtering for 4-group patterns...")
results = search_stable(fan, D_in_basis, int_matrix, c1, H, 12)
four_group = [r for r in results if isinstance(r['pattern'], tuple) and len(r['pattern']) == 4]
print(f"Total results: {len(results)}")
print(f"4-group patterns: {len(four_group)}")
if four_group:
    c2_vals = set(r['c2'] for r in four_group)
    print(f"  c2 values: {sorted(c2_vals)}")
    for r in four_group[:5]:
        print(f"    d={r['deltas']} A={r['A']} c2={r['c2']} pat={r['pattern']}")
else:
    print("  NONE FOUND — this is the bug!")
    # Check why: are 4-group patterns being generated?
    # Let's check a specific delta that should work
    print()
    print("Manual check: deltas=(1,1,1,1), all active")
    deltas = (1, 1, 1, 1)
    A_vals = [0, 0] + [0] * (e - 2)
    for j in range(k):
        num = -(c1[j] + deltas[0] * D_in_basis[0][j] + deltas[1] * D_in_basis[1][j] + deltas[j + 2])
        print(f"  j={j}: num = -{c1[j]} - {deltas[0]}*{D_in_basis[0][j]} - {deltas[1]}*{D_in_basis[1][j]} - {deltas[j+2]} = {num}")
        if num % 2 != 0:
            print(f"    NOT INTEGER — this delta combo is excluded by c1 constraint")
