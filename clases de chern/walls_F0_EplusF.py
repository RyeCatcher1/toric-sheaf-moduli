"""
walls_F0_EplusF.py — Cámaras para F_0, c1=E+F, c2=2
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import sys, os, io
sys.path.insert(0, '.')
sys.path.insert(0, 'calculo_numeros_de_betti')
from fractions import Fraction
from math import gcd, comb
from search_kool_Fa import (fan_Fa, compute_c1_c2_kool_Fa, is_stable_kool,
                             generate_patterns_4rays, get_effective_patterns)
from betti_F0 import build_klyachko_bundle, compute_ext1_general
from betti_helpers import classify_weights_fast

a = 0
fan = fan_Fa(a)
D_classes = [(1,0),(0,1),(1,0),(0,1)]
MAX_DELTA = 4

def iv(d1,d2):
    return d1[0]*d2[1]+d1[1]*d2[0]

def prim2(v):
    g = gcd(abs(v[0]), abs(v[1]))
    return (v[0]//g, v[1]//g) if g>0 else v

print("="*70)
print("F_0 = P1×P1,  c1 = E+F,  c2 = 2,  dim M = 3")
print("="*70)
print()

# Enumerate ALL candidates with c1=E+F, c2=2 (no stability filter)
patterns = generate_patterns_4rays()
cands = []
for d1 in range(0, MAX_DELTA+1):
    for d2 in range(0, MAX_DELTA+1):
        for d3 in range(0, MAX_DELTA+1):
            for d4 in range(0, MAX_DELTA+1):
                if d1+d2+d3+d4 == 0:
                    continue
                deltas = (d1,d2,d3,d4)
                num_A4 = -(1 + d2 + d4)
                if num_A4 % 2 != 0:
                    continue
                A4 = num_A4 // 2
                num_A3 = -(1 + d1 + d3)
                if num_A3 % 2 != 0:
                    continue
                A3 = num_A3 // 2
                A_vals = (0, 0, A3, A4)
                active = [i for i in range(4) if deltas[i] > 0]
                effective = get_effective_patterns(active, patterns)
                for pattern in effective:
                    c1e, c1f, c2v = compute_c1_c2_kool_Fa(a, A_vals, deltas, pattern)
                    if int(c1e) != 1 or int(c1f) != 1 or int(c2v) != 2:
                        continue
                    cands.append({'A': A_vals, 'deltas': deltas, 'pattern': str(pattern)})

print(f"  {len(cands)} candidatos totales con c1=E+F, c2=2 (Δ≤{MAX_DELTA})")
for i, cd in enumerate(cands):
    print(f"    #{i+1}: A={cd['A']} Δ={cd['deltas']} pat={cd['pattern']}")
print()

# Compute walls
print("PAREDES GIT")
print("-"*70)
walls = {}
for cd in cands:
    deltas = cd['deltas']
    pat_str = cd['pattern']
    if pat_str == 'all_distinct':
        active = [i for i in range(4) if deltas[i]>0]
        groups = [frozenset([i]) for i in active]
    elif pat_str == 'all_equal':
        active = [i for i in range(4) if deltas[i]>0]
        groups = [frozenset(active)]
    else:
        pattern = eval(pat_str)
        groups = list(pattern)

    tot_E = sum(deltas[i]*D_classes[i][0] for i in range(4))
    tot_F = sum(deltas[i]*D_classes[i][1] for i in range(4))

    for g in groups:
        gE = sum(deltas[i]*D_classes[i][0] for i in g)
        gF = sum(deltas[i]*D_classes[i][1] for i in g)
        Vg = (tot_E - 2*gE, tot_F - 2*gF)
        if Vg == (0,0):
            continue
        key = prim2(Vg)
        neg = prim2((-Vg[0], -Vg[1]))
        kk = min(key, neg)
        walls.setdefault(kk, []).append((cd, g))

print(f"  {len(walls)} hiperplanos distintos")
relevant = [w for w in walls if w[0]*w[1] < 0]
print(f"  Relevantes (cruzan cono amplio): {len(relevant)}")
for w in relevant:
    ratio = Fraction(-w[1], w[0])
    print(f"    V={w}  =>  pared β/α = {ratio}")
print()

if not relevant:
    print("  => UNA SOLA CÁMARA (sin paredes que crucen el cono amplio)")
    print()

# Determine chambers
ratios = sorted(set(Fraction(-w[1], w[0]) for w in relevant))
print(f"  Ratios críticos β/α: {[str(r) for r in ratios]}")
print()

# Pick H per chamber
chamber_Hs = []
if not ratios:
    chamber_Hs.append(((2,1), "única cámara"))
else:
    # before first ratio
    r0 = ratios[0]
    H = (int(r0.denominator)*10, max(1, int(r0.numerator*10) - 1))
    chamber_Hs.append((H, f"β/α < {r0}"))
    # between consecutive
    for i in range(len(ratios)-1):
        mid = (ratios[i] + ratios[i+1]) / 2
        H = (int(mid.denominator), int(mid.numerator))
        if H[0]<=0 or H[1]<=0:
            H = (ratios[i].denominator+ratios[i+1].denominator,
                 ratios[i].numerator+ratios[i+1].numerator)
        chamber_Hs.append((H, f"{ratios[i]} < β/α < {ratios[i+1]}"))
    # after last
    rn = ratios[-1]
    H = (1, int(rn) + 2)
    chamber_Hs.append((H, f"β/α > {rn}"))

print("="*70)
print("CÁMARAS")
print("="*70)

for H, desc in chamber_Hs:
    h_weights = [H[1], H[0], H[1], H[0]]
    print(f"\n  Cámara: {desc}")
    print(f"  H = {H[0]}E + {H[1]}F,  H·D_i = {h_weights}")

    stable = []
    for cd in cands:
        deltas = cd['deltas']
        pat_str = cd['pattern']
        if pat_str == 'all_distinct':
            pat = 'all_distinct'
        elif pat_str == 'all_equal':
            pat = 'all_equal'
        else:
            pat = eval(pat_str)
        if is_stable_kool(deltas, pat, h_weights):
            stable.append((cd, pat))

    print(f"  {len(stable)} fibrados estables")
    all_ni = []
    for i, (cd, pat) in enumerate(stable):
        bundle = build_klyachko_bundle(fan, cd['A'], cd['deltas'], pat)
        ext1 = compute_ext1_general(bundle, fan)
        wc = classify_weights_fast(ext1) if ext1 else {'n_i':0,'zero':0}
        all_ni.append((wc['n_i'], wc['zero']))
        print(f"    #{i+1}: A={cd['A']} Δ={cd['deltas']} pat={cd['pattern']}")
        if ext1:
            print(f"         Ext^1={dict(sorted(ext1.items()))}  n+={wc['n_i']} n0={wc['zero']}")
        else:
            print(f"         Ext^1=0")

    poincare = {}
    for ni, n0 in all_ni:
        for kk in range(n0+1):
            deg = 2*ni + 2*kk
            poincare[deg] = poincare.get(deg, 0) + comb(n0, kk)
    betti = {d: v for d, v in sorted(poincare.items()) if v > 0}
    if betti:
        terms = []
        for d in sorted(betti):
            c = betti[d]
            if d == 0: terms.append(str(c))
            elif c == 1: terms.append(f"t^{d}")
            else: terms.append(f"{c}t^{d}")
        print(f"  P_t = {' + '.join(terms)},  χ = {sum(betti.values())}")
    else:
        print(f"  P_t = 0 (vacío)")
