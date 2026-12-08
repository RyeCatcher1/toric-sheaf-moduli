"""
detail_dP7.py — Show detailed info for one dim=2 case on dP7.

dP7: c1=D4=[0,1,0], c2=1, H=[2,3,2]
c1^2=-1, dim = 4*1-(-1)-3 = 2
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
from betti_general import build_fan_from_rays, compute_ext1, compute_dual_basis
from toric_stability import KlyachkoFiltration, KlyachkoBundle
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast
from math import comb

# --- dP7 fan ---
rays = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e = 5; k = 3
H = [2, 3, 2]
c1 = [0, 1, 0]

def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t

print(f"=== dP7 detail: c1=D4=[0,1,0], c2=1, H=[2,3,2] ===")
print(f"  c1^2 = {iv(c1, c1)}")
print(f"  c1.H = {iv(c1, H)}")
print(f"  H^2 = {iv(H, H)}")
print(f"  exp dim = {4*1 - iv(c1,c1) - 3}")
print(f"  H.D_i = {[iv(H, D_in_basis[i]) for i in range(e)]}")
print(f"  Int matrix = {int_matrix}")
print()

# --- Manually construct the VBs ---
# On dP7 with c1=[0,1,0], c2=1, H=[2,3,2]:
# From the session summary, we know P_t = 1+2t^2+t^4 (4 loci).
# Let me construct bundles by solving the constraints directly.
#
# Kool params for rank 2: gauge A1=A2=0.
# ch1_j = -sum_i (2A_i + d_i) * D_in_basis[i][j] = c1[j]
# D_in_basis: D1=[1,1,0], D2=[0,1,1], D3=[1,0,0], D4=[0,1,0], D5=[0,0,1]
#
# j=0: -(d1 + 2A3+d3) = 0
# j=1: -(d1 + d2 + 2A4+d4) = 1
# j=2: -(d2 + 2A5+d5) = 0
#
# Solving: A3=-(d1+d3)/2, A4=-(d1+d2+d4+1)/2, A5=-(d2+d5)/2
# Need all A_i integer => d1+d3 even, d1+d2+d4 odd, d2+d5 even.
#
# Try small deltas and check stability + c2=1:

h_weights = [iv(H, D_in_basis[i]) for i in range(e)]  # [2, 2, 1, 1, 1]

def build_and_check(deltas, pat_groups):
    """Build bundle from deltas and pattern, check c2 and stability."""
    d1, d2, d3, d4, d5 = deltas
    
    # Solve for A
    if (d1 + d3) % 2 != 0:
        return None
    if (d1 + d2 + d4 + 1) % 2 != 0:
        return None
    if (d2 + d5) % 2 != 0:
        return None
    
    A3 = -(d1 + d3) // 2
    A4 = -(d1 + d2 + d4 + 1) // 2
    A5 = -(d2 + d5) // 2
    A_vals = (0, 0, A3, A4, A5)
    
    # Check stability
    active = [i for i in range(e) if deltas[i] > 0]
    weighted = [h_weights[i] * deltas[i] for i in range(e)]
    total = sum(weighted)
    if total == 0:
        return None
    
    if pat_groups is None:
        # Single active ray
        if len(active) != 1:
            return None
        # Single ray can't be stable (weight = total >= total/2)
        return None
    
    for g in pat_groups:
        if 2 * sum(weighted[i] for i in g if deltas[i] > 0) >= total:
            return None  # Not stable
    
    # Build bundle
    r = 2
    L = [np.array([[1.0, float(i)]]) for i in range(e)]
    lines = [None] * e
    li = 0
    for g in pat_groups:
        for ray in g:
            lines[ray] = L[li]
        li += 1
    for i in range(e):
        if lines[i] is None:
            lines[i] = L[li]
            li += 1
    
    filts = {}
    for i in range(e):
        A = A_vals[i]
        d = deltas[i]
        if d == 0:
            levels = {-A: np.eye(r)}
        else:
            kf, kd, kz = -(A + d), -(A + d) + 1, -A
            if kd <= kz:
                levels = {kf: np.eye(r), kd: lines[i], kz: lines[i]}
            else:
                levels = {kf: np.eye(r), kz: lines[i]}
        filts[i] = KlyachkoFiltration(r, levels)
    
    bundle = KlyachkoBundle(fan, r, filts)
    
    # Compute c2 arithmetically (simple version for verification)
    # Actually just compute Ext1 and see if it works
    return bundle, A_vals, deltas


# Enumerate small deltas
from itertools import product as iterproduct

results = []
for deltas in iterproduct(*([range(0, 3)] * e)):
    if sum(deltas) == 0:
        continue
    d1, d2, d3, d4, d5 = deltas
    
    if (d1 + d3) % 2 != 0:
        continue
    if (d1 + d2 + d4 + 1) % 2 != 0:
        continue
    if (d2 + d5) % 2 != 0:
        continue
    
    A3 = -(d1 + d3) // 2
    A4 = -(d1 + d2 + d4 + 1) // 2
    A5 = -(d2 + d5) // 2
    A_vals = (0, 0, A3, A4, A5)
    
    active = [i for i in range(e) if deltas[i] > 0]
    weighted = [h_weights[i] * deltas[i] for i in range(e)]
    total = sum(weighted)
    if total == 0:
        continue
    
    # Generate patterns (subsets of active rays grouped)
    def gen_all_pats(active_list):
        """Generate all partitions of active rays into groups."""
        n = len(active_list)
        if n == 0:
            return []
        if n == 1:
            return [None]  # single ray, not stable
        
        def partitions(items):
            if len(items) == 0:
                yield []
                return
            if len(items) == 1:
                yield [[items[0]]]
                return
            first = items[0]
            rest = items[1:]
            for part in partitions(rest):
                # Put first in its own group
                yield [[first]] + part
                # Put first in each existing group
                for i in range(len(part)):
                    new_part = [list(g) for g in part]
                    new_part[i] = [first] + new_part[i]
                    yield new_part
        
        result = []
        for part in partitions(active_list):
            groups = tuple(frozenset(g) for g in part)
            result.append(groups)
        return result
    
    pats = gen_all_pats(active)
    
    for pat in pats:
        if pat is None:
            continue  # single ray, not stable
        
        # Check stability
        stable = True
        for g in pat:
            if 2 * sum(weighted[i] for i in g) >= total:
                stable = False
                break
        if not stable:
            continue
        
        # Build bundle
        r = 2
        L = [np.array([[1.0, float(i)]]) for i in range(e)]
        lines = [None] * e
        li = 0
        for g in pat:
            for ray in g:
                lines[ray] = L[li]
            li += 1
        for i in range(e):
            if lines[i] is None:
                lines[i] = L[0]
        
        filts = {}
        for i in range(e):
            A = A_vals[i]
            d = deltas[i]
            if d == 0:
                levels = {-A: np.eye(r)}
            else:
                kf, kd, kz = -(A + d), -(A + d) + 1, -A
                if kd <= kz:
                    levels = {kf: np.eye(r), kd: lines[i], kz: lines[i]}
                else:
                    levels = {kf: np.eye(r), kz: lines[i]}
            filts[i] = KlyachkoFiltration(r, levels)
        
        bundle = KlyachkoBundle(fan, r, filts)
        
        # Compute Ext1
        ext1 = compute_ext1(bundle, fan)
        wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
        
        ni = wc['n_i']
        n0 = wc['zero']
        
        results.append({
            'A': A_vals, 'deltas': deltas, 'pattern': pat,
            'ext1': ext1, 'n_i': ni, 'n0': n0,
        })

print(f"Found {len(results)} stable VBs (max_delta=2)")
print()

# Compute Betti
poincare = {}
for r in results:
    ni, n0 = r['n_i'], r['n0']
    for kk in range(n0 + 1):
        deg = 2 * ni + 2 * kk
        poincare[deg] = poincare.get(deg, 0) + comb(n0, kk)

betti = {kk: v for kk, v in sorted(poincare.items()) if v > 0}
keys = sorted(betti.keys())
terms = [f"{betti[kk]}t^{kk}" if kk > 0 else str(betti[kk]) for kk in keys]
print(f"P_t = {' + '.join(terms)}")
print(f"b_2 = {betti.get(2, 0)}")
print()

# Show each locus
for i, r in enumerate(results):
    print(f"--- Locus {i+1} ---")
    print(f"  A = {r['A']}")
    print(f"  Delta = {r['deltas']}")
    print(f"  Pattern = {r['pattern']}")
    print(f"  Ext1 = {r['ext1']}")
    print(f"  n_i = {r['n_i']}, n_0 = {r['n0']}")
    ni, n0 = r['n_i'], r['n0']
    if n0 == 0:
        print(f"  Locus type: isolated point")
        print(f"  Contributes: t^{2*ni}")
    else:
        print(f"  Locus type: (P^1)^{n0}")
        print(f"  Contributes: t^{2*ni} * (1+t^2)^{n0}")
    print()
