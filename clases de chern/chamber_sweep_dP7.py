"""
chamber_sweep_dP7.py — Estructura de camaras para M(r=2, c1=D4, c2=1) sobre dP7,
barriendo el cono amplio completo.

dP7: rayos (1,0),(0,1),(-1,0),(-1,-1),(0,-1)
Pic de rango 3, base {D3,D4,D5}, matriz [[-1,1,0],[1,-1,1],[0,1,-1]]

Con H = [x,y,z] en base {D3,D4,D5}:
    H.D1 = z
    H.D2 = x
    H.D3 = -x + y
    H.D4 = x - y + z
    H.D5 = y - z
  => H amplio  <=>  x>0, z>0, y>x, y>z, y<x+z

c1 = D4 = [0,1,0]:  c1^2 = -1,  c1.H = x - y + z
  => dim = 4*c2 - c1^2 - 3 = 2  para c2 = 1

-K_X = [2,3,2] esta en el interior.

Como la estabilidad es homogenea en H, solo importa la clase proyectiva:
barremos vectores primitivos (gcd=1).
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
C1 = [0, 1, 0]        # = D4
C2 = 1
MAX_DELTA = 4
MAX_COORD = 11        # barrer x,y,z <= MAX_COORD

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
# PARTE 1: el caso H = -K = [2,3,2] en detalle
# ==========================================================================
print("=" * 78)
print("PARTE 1 — dP7,  r=2,  c1 = D4,  c2 = 1,  H = -K_X = [2,3,2]")
print("=" * 78)

H0 = [2, 3, 2]
print(f"  rayos = {RAYS}")
print(f"  matriz de interseccion {{D3,D4,D5}} = {int_matrix}")
print(f"  H = {H0},  H^2 = {iv(H0,H0)}")
print(f"  c1 = {C1},  c1^2 = {iv(C1,C1)},  c1.H = {iv(C1,H0)}"
      f" ({'impar' if iv(C1,H0) % 2 else 'PAR'})")
print(f"  H.D_i = {hweights(H0)}")
print(f"  dim = {4*C2 - iv(C1,C1) - 3}")
print()

vbs = [v for v in quiet(search_stable, fan, D_in_basis, int_matrix, C1, H0, MAX_DELTA)
       if v['c2'] == C2]
print(f"  {len(vbs)} fibrados estables con c2={C2}:")
print()
for idx, vb in enumerate(vbs):
    bundle = build_bundle(fan, vb['A'], vb['deltas'], vb['lines'])
    ext1 = compute_ext1(bundle, fan)
    wc = classify_weights_fast(ext1) if ext1 else {
        'n_i': 0, 'zero': 0, 'positive': 0, 'negative': 0}
    pat = vb['pattern']
    if pat in (None, 'single'):
        pat_str, m = str(pat), 1
    else:
        pat_str = " | ".join(sorted(
            "{" + ",".join(RAY_LABEL[r] for r in sorted(g)) + "}" for g in pat))
        m = len(pat)
    print(f"    #{idx+1}: A={vb['A']}  Delta={vb['deltas']}   (m={m} rectas)")
    print(f"         {pat_str}")
    print(f"         Ext^1 = {dict(sorted(ext1.items())) if ext1 else 0}"
          f"   n_i={wc['n_i']}  n0={wc['zero']}")
print()
b0 = quiet(compute_betti, RAYS, H0, C1, C2, MAX_DELTA)
print(f"  ==> P_t = {fmt_pt(b0)}   b_2 = {b0.get(2,0)}   chi = {sum(b0.values())}"
      f"   palindromico = {is_pal(b0)}")
print()


# ==========================================================================
# PARTE 2: barrido del cono amplio
# ==========================================================================
print("=" * 78)
print("PARTE 2 — barrido del cono amplio (x,y,z primitivos, x,y,z <= "
      f"{MAX_COORD})")
print("=" * 78)

cands = []
for y in range(2, MAX_COORD + 1):
    for x in range(1, y):
        for z in range(1, y):
            if y >= x + z:
                continue
            if gcd(gcd(x, y), z) != 1:
                continue
            H = [x, y, z]
            if is_ample(H):
                cands.append(H)

# ordenar por "forma": (x/y, z/y) da la posicion en el cono proyectivizado
cands.sort(key=lambda H: (Fraction(H[0], H[1]), Fraction(H[2], H[1])))

print(f"  {len(cands)} polarizaciones primitivas amplias")
print()
print(f"  {'H':>12} {'H.D_i':>20} {'H^2':>5} {'c1.H':>5} {'par':>4} {'#vb':>4}  P_t")
print("  " + "-" * 92)

rows = []
t0 = time.time()
for H in cands:
    nvb = len([v for v in quiet(search_stable, fan, D_in_basis, int_matrix, C1, H, MAX_DELTA)
               if v['c2'] == C2])
    betti = quiet(compute_betti, RAYS, H, C1, C2, MAX_DELTA)
    if betti is None:
        continue
    c1H = iv(C1, H)
    rows.append({'H': H, 'betti': betti, 'nvb': nvb, 'c1H': c1H})
    print(f"  {str(H):>12} {str(hweights(H)):>20} {iv(H,H):>5} {c1H:>5} "
          f"{'PAR' if c1H % 2 == 0 else '':>4} {nvb:>4}  {fmt_pt(betti)}")

print()
print(f"  tiempo: {time.time()-t0:.1f}s")
print()

# --- agrupar por P_t ---
print("=" * 78)
print("CAMARAS — agrupando por P_t identico")
print("=" * 78)
print()

bykey = {}
for r in rows:
    bykey.setdefault(tuple(sorted(r['betti'].items())), []).append(r)

for key, ms in sorted(bykey.items(), key=lambda kv: -len(kv[1])):
    betti = dict(key)
    print(f"  P_t = {fmt_pt(betti)}")
    print(f"     b_2 = {betti.get(2,0)}   chi = {sum(betti.values())}   "
          f"palindromico = {is_pal(betti)}   #polarizaciones = {len(ms)}")
    ejs = ", ".join(str(m['H']) for m in ms[:10])
    if len(ms) > 10:
        ejs += f", ... (+{len(ms)-10})"
    print(f"     H: {ejs}")
    nvbs = sorted({m['nvb'] for m in ms})
    print(f"     #fibrados: {nvbs}")
    print()

print(f"  Numero de valores distintos de P_t: {len(bykey)}")
print()

if len(bykey) == 1:
    print("  => UNA SOLA CAMARA en el rango barrido: P_t constante en todo")
    print("     el cono amplio explorado.")
else:
    print("  => HAY PAREDES. Detalle de que polarizaciones dan cada P_t arriba.")
