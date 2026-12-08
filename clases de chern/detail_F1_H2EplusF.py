"""
detail_F1_H2EplusF.py — Fibrados vectoriales estables sobre F_1 con
H = 2E + F, r = 2, c_1 = F, c_2 = 1.

Convencion (la misma de search_kool_Fa.py):
    E^2 = 0,  E.F = 1,  F^2 = -a     (a = 1 aqui, asi que F es la (-1)-curva)
    D3 = E,   D4 = a*E + F = E + F
  =>  E = D3,  F = D4 - D3

Por tanto, en la base de Pic {D3, D4}:
    H  = 2E + F = D3 + D4      -> [1, 1]
    c1 = F      = D4 - D3      -> [-1, 1]

c1^2 = -1  =>  dim = 4*c2 - c1^2 - 3 = 4 + 1 - 3 = 2
c2 = 1  =>  max_d = 0, o sea SOLO fibrados vectoriales (no hay capas de
haces libres de torsion con singularidades).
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
import numpy as np

from betti_general import (
    build_fan_from_rays, search_stable, build_bundle, compute_ext1,
)
from betti_helpers import classify_weights_fast

RAYS = [(1, 0), (0, 1), (-1, 1), (0, -1)]   # F_1 estandar
H = [1, 1]      # = 2E + F
C1 = [-1, 1]    # = F
C2 = 1
MAX_DELTA = 6

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e = len(RAYS)
k = len(fan.pic_basis)


def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t


# --- comprobacion de que la traduccion E,F <-> D3,D4 es correcta ---
E = [1, 0]           # D3
F = [-1, 1]          # D4 - D3
print("=== F_1, r=2, H = 2E+F, c1 = F, c2 = 1 ===")
print(f"  rayos = {RAYS}")
print(f"  matriz de interseccion en {{D3,D4}} = {int_matrix}")
print(f"  E = D3            : E^2  = {iv(E, E)}   (debe ser 0)")
print(f"  F = D4 - D3       : F^2  = {iv(F, F)}   (debe ser -1)")
print(f"                      E.F  = {iv(E, F)}   (debe ser 1)")
print()
print(f"  H  = 2E+F = {H} en base (D3,D4),  H^2 = {iv(H, H)}")
print(f"  c1 = F    = {C1} en base (D3,D4),  c1^2 = {iv(C1, C1)}")
print(f"  c1.H = {iv(C1, H)}   (impar -> no hay semiestables estrictos)")
print(f"  H.D_i = {[iv(H, D_in_basis[i]) for i in range(e)]}  "
      f"(todos > 0 -> H amplio)")
print(f"  dim esperada = 4*{C2} - ({iv(C1, C1)}) - 3 = {4*C2 - iv(C1, C1) - 3}")
print()

# --- busqueda ---
print("Buscando fibrados estables...")
t0 = time.time()
vbs = [v for v in search_stable(fan, D_in_basis, int_matrix, C1, H, MAX_DELTA)
       if v['c2'] == C2]
print(f"  {len(vbs)} fibrados con c2={C2}  ({time.time()-t0:.1f}s)")
print()

RAY_LABEL = {0: "D1", 1: "D2", 2: "D3", 3: "D4"}


def fmt_line(vec):
    """Formatea una recta (fila 1xN) de forma legible."""
    v = np.asarray(vec, dtype=float).reshape(-1)
    nz = np.abs(v) > 1e-10
    if not nz.any():
        return "(0,0)"
    v = v / v[np.argmax(nz)]
    return "<" + ",".join(f"{int(round(x))}" if abs(x - round(x)) < 1e-8
                          else f"{x:.3g}" for x in v) + ">"


def fmt_ext1(ext1):
    if not ext1:
        return "0"
    out = []
    for (a, b), c in sorted(ext1.items()):
        if c == 0:
            continue
        parts = []
        if a == 1:
            parts.append("t1")
        elif a == -1:
            parts.append("t1^-1")
        elif a != 0:
            parts.append(f"t1^{a}")
        if b == 1:
            parts.append("t2")
        elif b == -1:
            parts.append("t2^-1")
        elif b != 0:
            parts.append(f"t2^{b}")
        mono = "*".join(parts) if parts else "1"
        out.append(mono if c == 1 else f"{c}*{mono}")
    return " + ".join(out)


loci = []
for idx, vb in enumerate(vbs):
    bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])
    ext1 = compute_ext1(bundle, fan)
    wc = classify_weights_fast(ext1) if ext1 else {
        'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
    ni, n0 = wc['n_i'], wc['zero']
    loci.append((ni, n0))

    pat = vb['pattern']
    if pat in (None, 'single'):
        pat_str = str(pat)
        n_groups = 1
    else:
        groups = ["{" + ",".join(RAY_LABEL[r] for r in sorted(g)) + "}"
                  for g in pat]
        pat_str = " | ".join(sorted(groups))
        n_groups = len(pat)

    print(f"--- Fibrado {idx+1}/{len(vbs)} ---")
    print(f"  Kool:  A = {vb['A']}   Delta = {vb['deltas']}")
    print(f"  rectas iguales: {pat_str}   ({n_groups} rectas distintas)")
    # filtraciones de Klyachko por rayo
    for i in range(e):
        A_i, d_i = vb['A'][i], vb['deltas'][i]
        if d_i == 0:
            desc = f"C^2 para todo j <= {-A_i}"
        else:
            desc = (f"C^2 si j <= {-(A_i+d_i)},  "
                    f"{fmt_line(vb['lines'][i][0])} si {-(A_i+d_i)+1} <= j <= {-A_i}")
        print(f"    {RAY_LABEL[i]} (rayo {RAYS[i]}): A={A_i}, D={d_i}  ->  {desc}")
    print(f"  Ext^1 = {fmt_ext1(ext1)}")
    print(f"  n_i={ni}  n+={wc['positive']}  n-={wc['negative']}  n0={n0}")
    tipo = "punto aislado" if n0 == 0 else f"(P^1)^{n0}"
    contrib = f"t^{2*ni}" if n0 == 0 else f"t^{2*ni}*(1+t^2)^{n0}"
    print(f"  locus: {tipo}   aporta: {contrib}")
    print()

# --- Poincare ---
poincare = {}
for ni, n0 in loci:
    for j in range(n0 + 1):
        deg = 2 * ni + 2 * j
        poincare[deg] = poincare.get(deg, 0) + comb(n0, j)
betti = {d: v for d, v in sorted(poincare.items()) if v > 0}
keys = sorted(betti)
terms = [f"{betti[d]}t^{d}" if d else str(betti[d]) for d in keys]
mx = keys[-1] if keys else 0
pal = all(betti.get(d, 0) == betti.get(mx - d, 0) for d in keys)

print("=" * 60)
print(f"P_t = {' + '.join(terms)}")
print(f"b_2 = {betti.get(2, 0)}   chi = {sum(betti.values())}   "
      f"palindromico = {pal}")
print("=" * 60)
