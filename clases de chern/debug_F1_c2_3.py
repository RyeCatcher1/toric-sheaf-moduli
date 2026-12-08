"""
debug_F1_c2_3.py — Debug the non-palindromic result on F1-like surface.

Surface: rays (1,0),(0,1),(-1,-1),(0,-1), H=[8,7], c1=[1,1], c2=3
This is NOT F1 — ray 3 is (-1,-1) not (-1,1). Let's check what surface this is.

Expected: palindromic P_t since moduli is smooth projective.
Got: P_t = 1+3t^2+10t^4+17t^6+25t^8+19t^10+10t^12+3t^14+t^16, NOT palindromic.
The issue is likely in the singularity layer (d>0) — n_free or Ext1 computation.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, time
sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from math import comb
from fractions import Fraction
from itertools import product as iterproduct
import numpy as np

from betti_general import (
    build_fan_from_rays, build_bundle, compute_ext1, compute_ext1_with_m,
    search_stable, enumerate_d_configs,
)
from betti_helpers import compute_E_intersection, m_from_E_intersection, classify_weights_fast

rays = [(1, 0), (0, 1), (-1, -1), (0, -1)]
H = [8, 7]
c1 = [1, 1]
c2_target = 3
MAX_DELTA = 12

fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
e = len(rays); k = len(fan.pic_basis); nc = fan.num_cones()

def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t

h_weights = [iv(H, D_in_basis[i]) for i in range(e)]

print(f"=== Debug: rays={rays} ===")
print(f"  H={H}, c1={c1}, c2={c2_target}")
print(f"  c1^2={iv(c1,c1)}, c1.H={iv(c1,H)}, H^2={iv(H,H)}, exp dim={4*c2_target - iv(c1,c1) - 3}")
print(f"  H.D_i = {h_weights}")
print(f"  D_in_basis = {D_in_basis}")
print(f"  Int matrix = {int_matrix}")

# Self-intersections
for i in range(e):
    di = D_in_basis[i]
    print(f"    D{i+1}^2 = {iv(di, di)}, class in Pic = {di}")
print()

# --- Compute layer by layer with full detail ---
max_d = c2_target - 1  # d=0,1,2

all_loci = []

for d in range(max_d + 1):
    c2b = c2_target - d
    print(f"\n{'='*60}")
    print(f"LAYER d={d}: VBs with c2={c2b}")
    print(f"{'='*60}")

    vbs = [v for v in search_stable(fan, D_in_basis, int_matrix, c1, H, MAX_DELTA) if v['c2'] == c2b]
    print(f"  {len(vbs)} VBs found\n")

    for vi, vb in enumerate(vbs):
        bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])

        if d == 0:
            ext1 = compute_ext1(bundle, fan)
            wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
            ni, n0 = wc['n_i'], wc['zero']
            print(f"  VB {vi+1}: A={vb['A']} D={vb['deltas']} pat={vb['pattern']}")
            print(f"    Ext1 dim={wc['positive']+wc['negative']+wc['zero']}, n_i={ni}, n0={n0}")
            print(f"    Ext1 weights: {ext1}")
            all_loci.append({'d': d, 'n_i': ni, 'n0': n0, 'A': vb['A'], 'deltas': vb['deltas']})
        else:
            cfgs = enumerate_d_configs(bundle, d)
            base_E = {ci: compute_E_intersection(bundle, ci, padding=max(d+2, 6)) for ci in range(nc)}
            print(f"  VB {vi+1}: A={vb['A']} D={vb['deltas']} pat={vb['pattern']}")
            print(f"    {len(cfgs)} singularity configs")

            for ci_idx, cfg in enumerate(cfgs):
                E_mod = {}
                for ci in range(nc):
                    em = dict(base_E[ci])
                    if ci in cfg['positions']:
                        for pt in cfg['positions'][ci]:
                            em[pt] = em.get(pt, 0) - 1
                    E_mod[ci] = em

                md = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(nc)}
                ext1 = compute_ext1_with_m(fan, md)
                wc = classify_weights_fast(ext1) if ext1 else {'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
                ni, n0 = wc['n_i'], wc['zero']
                n_free = cfg['n_free']

                # Flag suspicious cases
                flag = ""
                if n0 != n_free:
                    flag = " *** n0 != n_free ***"
                if ni < 0:
                    flag += " *** NEGATIVE n_i ***"
                if wc['negative'] < 0 or wc['positive'] < 0:
                    flag += " *** NEGATIVE WEIGHT COUNT ***"

                # Check for negative coefficients in ext1
                neg_coeffs = {k: v for k, v in (ext1 or {}).items() if v < 0}
                if neg_coeffs:
                    flag += f" *** NEG COEFFS: {neg_coeffs} ***"

                print(f"    cfg {ci_idx+1}: partition={cfg['partition']} n_free={n_free} "
                      f"| n_i={ni} n0={n0} n+={wc['positive']} n-={wc['negative']}{flag}")

                if flag:
                    print(f"      Ext1 = {ext1}")
                    print(f"      Positions = {cfg['positions']}")

                all_loci.append({'d': d, 'n_i': ni, 'n0': n0, 'n_free': n_free,
                                 'A': vb['A'], 'deltas': vb['deltas'],
                                 'partition': cfg['partition'], 'flag': flag})

# --- Compute Betti ---
print(f"\n\n{'='*60}")
print(f"BETTI COMPUTATION")
print(f"{'='*60}")

poincare = {}
for loc in all_loci:
    ni, n0 = loc['n_i'], loc['n0']
    for kk in range(n0 + 1):
        deg = 2 * ni + 2 * kk
        poincare[deg] = poincare.get(deg, 0) + comb(n0, kk)

betti = {kk: v for kk, v in sorted(poincare.items()) if v > 0}
keys = sorted(betti.keys())
terms = [f"{betti[kk]}t^{kk}" if kk > 0 else str(betti[kk]) for kk in keys]
max_k = keys[-1] if keys else 0
is_pal = all(betti.get(kk, 0) == betti.get(max_k - kk, 0) for kk in keys)

print(f"P_t = {' + '.join(terms)}")
print(f"chi = {sum(betti.values())}, palindromic = {is_pal}")
print(f"Total loci = {len(all_loci)}")

# Check which loci break palindromicity
print(f"\nLoci by layer:")
for d in range(max_d + 1):
    layer_loci = [l for l in all_loci if l['d'] == d]
    print(f"  d={d}: {len(layer_loci)} loci")
    flagged = [l for l in layer_loci if l.get('flag', '')]
    if flagged:
        print(f"    *** {len(flagged)} FLAGGED LOCI ***")

# Contribution breakdown
print(f"\nContributions by (n_i, n0):")
contrib_count = {}
for loc in all_loci:
    key = (loc['n_i'], loc['n0'])
    contrib_count[key] = contrib_count.get(key, 0) + 1
for (ni, n0), count in sorted(contrib_count.items()):
    print(f"  (n_i={ni}, n0={n0}): {count} loci")
