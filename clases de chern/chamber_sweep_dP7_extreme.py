"""
chamber_sweep_dP7_extreme.py — Camaras de M(r=2, c1=D4, c2=1) sobre dP7 con
polarizaciones EXTREMAS (coordenadas de 3 digitos, pegadas a las paredes del
cono amplio).

H = [x,y,z] en base {D3,D4,D5}:
    H.D = (z, x, -x+y, x-y+z, y-z)
  amplio <=> x>0, z>0, y>x, y>z, y<x+z

Paredes del cono:
    H.D3 = y-x   -> 0   cuando y -> x
    H.D4 = x-y+z -> 0   cuando y -> x+z
    H.D5 = y-z   -> 0   cuando y -> z
    H.D1 = z     -> 0   cuando z -> 0
    H.D2 = x     -> 0   cuando x -> 0

Estrategia: familias que se acercan a cada pared con numeros grandes, mas
esquinas donde dos paredes se acercan a la vez, mas un barrido aleatorio
de clases primitivas con coordenadas de 3 digitos.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time, random
from math import gcd
from fractions import Fraction

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays, search_stable, compute_betti

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [0, 1, 0]
C2 = 1
MAX_DELTA = 4

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)


def iv(d1, d2):
    return sum(d1[a] * d2[b] * int_matrix[a][b] for a in range(k) for b in range(k))


def hw(H):
    return [iv(H, D_in_basis[i]) for i in range(e)]


def ample(H):
    return all(w > 0 for w in hw(H))


def prim(H):
    g = gcd(gcd(abs(H[0]), abs(H[1])), abs(H[2]))
    return [c // g for c in H] if g > 1 else list(H)


def fmt(betti):
    if not betti:
        return "0"
    out = []
    for d in sorted(betti):
        c = betti[d]
        out.append(str(c) if d == 0 else (f"t^{d}" if c == 1 else f"{c}t^{d}"))
    return " + ".join(out)


def pal(betti):
    if not betti:
        return True
    ks = sorted(betti); mx = ks[-1]
    return all(betti.get(d, 0) == betti.get(mx - d, 0) for d in ks)


def quiet(fn, *a):
    old = sys.stdout
    sys.stdout = io.StringIO()
    try:
        return fn(*a)
    finally:
        sys.stdout = old


# ---------------- construir polarizaciones extremas ----------------
cands = []


def add(H, tag):
    H = prim(H)
    if ample(H) and all(abs(c) < 100000 for c in H):
        cands.append((H, tag))


# pared H.D3 -> 0  (y = x+1), z grande
for x in (100, 300, 700, 999):
    add([x, x + 1, x], "D3~0")
    add([x, x + 1, x - 1], "D3~0")
    add([x, x + 1, 2], "D3~0, D5 grande")

# pared H.D4 -> 0  (y = x+z-1)
for x in (100, 400, 900):
    for z in (100, 400, 900):
        add([x, x + z - 1, z], "D4~0")

# pared H.D5 -> 0  (y = z+1)
for z in (100, 300, 700, 999):
    add([z, z + 1, z], "D5~0")
    add([z - 1, z + 1, z], "D5~0")
    add([2, z + 1, z], "D5~0, D2 chico")

# pared H.D1 -> 0  (z chico)
for x in (100, 500, 999):
    add([x, x + 1, 1], "D1~0")
    add([x, x + 2, 2], "D1~0")

# pared H.D2 -> 0  (x chico)
for z in (100, 500, 999):
    add([1, z + 1, z], "D2~0")
    add([2, z + 2, z], "D2~0")

# esquinas: dos paredes a la vez
add([999, 1000, 2], "esquina D3~0 & D1 chico")
add([2, 1000, 999], "esquina D5~0 & D2~0")
add([500, 999, 500], "esquina D4~0 simetrica")
add([999, 1000, 999], "D3~0 & D5~0 a la vez")
add([100, 199, 100], "D4~0 simetrica")
add([999, 1001, 3], "extremo")
add([3, 1001, 999], "extremo")

# relaciones muy asimetricas entre x y z
for (x, z) in [(999, 2), (2, 999), (997, 5), (5, 997), (900, 100), (100, 900)]:
    y = max(x, z) + 1
    if y < x + z:
        add([x, y, z], "x/z asimetrico")
    add([x, x + z - 1, z], "x/z asimetrico, D4~0")

# barrido aleatorio de 3 digitos
random.seed(11)
tries = 0
while tries < 45:
    x = random.randint(100, 999)
    z = random.randint(100, 999)
    lo, hi = max(x, z) + 1, x + z - 1
    if lo > hi:
        tries += 1
        continue
    y = random.randint(lo, hi)
    H = prim([x, y, z])
    if ample(H):
        cands.append((H, "aleatorio"))
    tries += 1

# dedup por clase proyectiva
seen, uniq = set(), []
for H, tag in cands:
    key = tuple(H)
    if key not in seen:
        seen.add(key)
        uniq.append((H, tag))

# ordenar por forma en el cono proyectivizado
uniq.sort(key=lambda ht: (Fraction(ht[0][0], ht[0][1]), Fraction(ht[0][2], ht[0][1])))

print("=" * 96)
print("dP7,  c1 = D4,  c2 = 1  —  polarizaciones EXTREMAS del cono amplio")
print("=" * 96)
print(f"  referencia: H = -K = [2,3,2] tiene H.D_i = {hw([2,3,2])}, "
      f"P_t = 1 + 2t^2 + t^4")
print(f"  {len(uniq)} polarizaciones primitivas amplias a testear")
print()
print(f"  {'H':>20} {'H.D_i':>28} {'c1.H':>6} {'#vb':>4}  {'P_t':<26} tag")
print("  " + "-" * 110)

rows = []
t0 = time.time()
for H, tag in uniq:
    nvb = len([v for v in quiet(search_stable, fan, D_in_basis, int_matrix, C1, H, MAX_DELTA)
               if v['c2'] == C2])
    betti = quiet(compute_betti, RAYS, H, C1, C2, MAX_DELTA)
    if betti is None:
        print(f"  {str(H):>20} {str(hw(H)):>28} {'':>6} {'':>4}  ERROR")
        continue
    c1H = iv(C1, H)
    rows.append({'H': H, 'hw': hw(H), 'betti': betti, 'nvb': nvb, 'c1H': c1H, 'tag': tag})
    mark = " PAR" if c1H % 2 == 0 else ""
    print(f"  {str(H):>20} {str(hw(H)):>28} {c1H:>6}{mark:<4} {nvb:>4}  "
          f"{fmt(betti):<26} {tag}")

print()
print(f"  tiempo: {time.time()-t0:.1f}s")
print()

# ---------------- agrupar ----------------
print("=" * 96)
print("CAMARAS")
print("=" * 96)
print()
bykey = {}
for r in rows:
    bykey.setdefault(tuple(sorted(r['betti'].items())), []).append(r)

for key, ms in sorted(bykey.items(), key=lambda kv: -len(kv[1])):
    b = dict(key)
    print(f"  P_t = {fmt(b)}")
    print(f"     b_2 = {b.get(2,0)}   chi = {sum(b.values())}   "
          f"palindromico = {pal(b)}   #H = {len(ms)}")
    print(f"     #fibrados observados: {sorted({m['nvb'] for m in ms})}")
    for m in ms[:8]:
        print(f"       H={m['H']}  H.D={m['hw']}  ({m['tag']})")
    if len(ms) > 8:
        print(f"       ... (+{len(ms)-8} mas)")
    print()

print(f"  valores distintos de P_t: {len(bykey)}")
if len(bykey) == 1:
    print("  => UNA SOLA CAMARA incluso en los extremos del cono.")
else:
    print("  => HAY PAREDES: ver el agrupamiento de arriba.")
