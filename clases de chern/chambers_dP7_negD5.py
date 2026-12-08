"""
chambers_dP7_negD5.py — Cámaras para dP7, r=2, c1=-D5, c2=1.

dP7: rayos (1,0),(0,1),(-1,0),(-1,-1),(0,-1)
Pic base {D3,D4,D5}, int_matrix = [[-1,1,0],[1,-1,1],[0,1,-1]]

c1 = -D5 = [0,0,-1] en base Pic.
  c1^2 = (-D5)^2 = D5^2 = -1
  dim = 4c2 - c1^2 - 3 = 4 - (-1) - 3 = 2

Empezamos con H = -K_X = 2D3+3D4+2D5 = [2,3,2].
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time
from math import gcd
from fractions import Fraction

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import (
    build_fan_from_rays, search_stable, build_bundle, compute_ext1, compute_betti,
)
from betti_helpers import classify_weights_fast

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [0, 0, -1]       # = -D5
C2 = 1
MAX_DELTA = 5
MAX_COORD = 8

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e = len(RAYS)
k = len(fan.pic_basis)
RAY_LABEL = {i: f"D{i+1}" for i in range(e)}


def iv(d1, d2):
    t = 0
    for a in range(k):
        for b in range(k):
            t += d1[a] * d2[b] * int_matrix[a][b]
    return t


def hweights(H):
    return [iv(H, D_in_basis[i]) for i in range(e)]


def is_ample(H):
    return all(w > 0 for w in hweights(H))


def fmt_pt(betti):
    if not betti:
        return "0"
    out = []
    for d in sorted(betti):
        c = betti[d]
        if d == 0:
            out.append(str(c))
        elif c == 1:
            out.append(f"t^{d}")
        else:
            out.append(f"{c}t^{d}")
    return " + ".join(out)


def is_pal(betti):
    if not betti:
        return True
    keys = sorted(betti)
    mx = keys[-1]
    return all(betti.get(d, 0) == betti.get(mx - d, 0) for d in keys)


def quiet(fn, *a, **kw):
    old = sys.stdout
    sys.stdout = io.StringIO()
    try:
        return fn(*a, **kw)
    finally:
        sys.stdout = old


# ==========================================================================
# PARTE 1: H = -K_X = [2,3,2] en detalle
# ==========================================================================
print("=" * 78)
print("dP7,  r=2,  c1 = -D5 = [0,0,-1],  c2 = 1")
print("=" * 78)

H0 = [2, 3, 2]
c1_sq = iv(C1, C1)
c1H = iv(C1, H0)
dim_M = 4*C2 - c1_sq - 3

print(f"  rayos = {RAYS}")
print(f"  Pic basis = {{D3, D4, D5}}")
print(f"  int_matrix = {int_matrix}")
print(f"  D_i en base Pic:")
for i in range(e):
    print(f"    D{i+1} = {D_in_basis[i]}")
print()
print(f"  c1 = -D5 = {C1}")
print(f"  c1^2 = {c1_sq}")
print(f"  c2 = {C2}")
print(f"  dim M = 4*{C2} - ({c1_sq}) - 3 = {dim_M}")
print()
print(f"  H = -K_X = [2,3,2]")
print(f"  H^2 = {iv(H0,H0)}")
print(f"  c1.H = {c1H}  ({'impar' if c1H % 2 else 'PAR'})")
print(f"  H.D_i = {hweights(H0)}")
print()

# Fibrados estables
vbs = [v for v in quiet(search_stable, fan, D_in_basis, int_matrix, C1, H0, MAX_DELTA)
       if v['c2'] == C2]
print(f"  {len(vbs)} fibrados estables con c2={C2}:")
print()
for idx, vb in enumerate(vbs):
    bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])
    ext1 = compute_ext1(bundle, fan)
    wc = classify_weights_fast(ext1) if ext1 else {
        'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
    print(f"    #{idx+1}: A={vb['A']}  Δ={vb['deltas']}")
    print(f"         pattern={vb['pattern']}")
    print(f"         Ext^1 = {dict(sorted(ext1.items())) if ext1 else 0}")
    print(f"         n_+={wc['n_i']}  n_0={wc['zero']}")
    print()

b0 = quiet(compute_betti, RAYS, H0, C1, C2, MAX_DELTA)
print(f"  ==> P_t = {fmt_pt(b0)}")
print(f"      chi = {sum(b0.values())},  palindrómico = {is_pal(b0)}")
print()


# ==========================================================================
# PARTE 2: barrido del cono amplio
# ==========================================================================
print("=" * 78)
print("BARRIDO DEL CONO AMPLIO — detectar cámaras")
print("=" * 78)

cands = []
for x in range(1, MAX_COORD + 1):
    for y in range(1, MAX_COORD + 1):
        for z in range(1, MAX_COORD + 1):
            if gcd(gcd(x, y), z) != 1:
                continue
            H = [x, y, z]
            if is_ample(H):
                cands.append(H)

cands.sort(key=lambda H: (Fraction(H[0], H[1]), Fraction(H[2], H[1])))
print(f"  {len(cands)} polarizaciones primitivas amplias (coords <= {MAX_COORD})")
print()
print(f"  {'H':>12} {'H.D_i':>24} {'c1.H':>5} {'#vb':>4}  P_t")
print("  " + "-" * 80)

rows = []
t0 = time.time()
for H in cands:
    nvb = len([v for v in quiet(search_stable, fan, D_in_basis, int_matrix, C1, H, MAX_DELTA)
               if v['c2'] == C2])
    betti = quiet(compute_betti, RAYS, H, C1, C2, MAX_DELTA)
    if betti is None:
        betti = {}
    c1H_val = iv(C1, H)
    rows.append({'H': H, 'betti': betti, 'nvb': nvb, 'c1H': c1H_val})

elapsed = time.time() - t0

# Mostrar solo una muestra de cada cámara
bykey = {}
for r in rows:
    bykey.setdefault(tuple(sorted(r['betti'].items())), []).append(r)

for key, ms in sorted(bykey.items(), key=lambda kv: -len(kv[1])):
    betti = dict(key)
    # Mostrar un par de ejemplos
    for m in ms[:3]:
        H = m['H']
        print(f"  {str(H):>12} {str(hweights(H)):>24} {m['c1H']:>5} {m['nvb']:>4}  {fmt_pt(betti)}")
    if len(ms) > 3:
        print(f"  {'...':>12} {'':>24} {'':>5} {'':>4}  ({len(ms)-3} más)")
    print()

print(f"  Tiempo total: {elapsed:.1f}s")
print()

# ==========================================================================
# RESUMEN DE CÁMARAS
# ==========================================================================
print("=" * 78)
print("CÁMARAS (agrupando por P_t)")
print("=" * 78)
print()

for i, (key, ms) in enumerate(sorted(bykey.items(), key=lambda kv: -len(kv[1])), 1):
    betti = dict(key)
    print(f"  Cámara {i}:  P_t = {fmt_pt(betti)}")
    print(f"     chi = {sum(betti.values())},  palindrómico = {is_pal(betti)},  "
          f"#polarizaciones = {len(ms)}")
    ejs = ", ".join(str(m['H']) for m in ms[:8])
    if len(ms) > 8:
        ejs += f", ... (+{len(ms)-8})"
    print(f"     Ejemplos H: {ejs}")
    nvbs = sorted({m['nvb'] for m in ms})
    print(f"     #fibrados estables: {nvbs}")
    c1Hs = sorted({m['c1H'] for m in ms})
    print(f"     c1.H values: {c1Hs}")
    print()

print(f"  Total cámaras distintas: {len(bykey)}")
