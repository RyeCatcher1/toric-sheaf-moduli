"""
chamber_case_a.py — Analisis de camaras para el CASO (a):
    dP7,  c1 = [0,0,-1] = -D5,  c2 = 1,  dim = 2
barriendo H = [x,y,z] por todo el cono amplio, con enfasis en los EXTREMOS.

Cono amplio (H.D = (z, x, -x+y, x-y+z, y-z)):
    x > 0,  z > 0,  y > x,  y > z,  y < x+z
Paredes:
    H.D1 = z       -> 0   (z chico)
    H.D2 = x       -> 0   (x chico)
    H.D3 = y-x     -> 0   (y -> x)
    H.D4 = x-y+z   -> 0   (y -> x+z)
    H.D5 = y-z     -> 0   (y -> z)   [ojo: c1.H = z-y, asi que aca c1.H -> 0]

Para cada H registra: numeros de Betti, #loci, y reconstruye el abanico del
modulo (rayos = columnas de W^-1 por cono) para ver si el TIPO de superficie
cambia de camara a camara, aunque P_t no cambie.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, time, random, json
from math import gcd, atan2
from fractions import Fraction

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [0, 0, -1]
C2 = 1
MAXD = 3

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)


def iv(d1, d2):
    return sum(d1[a] * d2[b] * int_matrix[a][b] for a in range(k) for b in range(k))


def hw(H):
    return [iv(H, D_in_basis[i]) for i in range(e)]


def ample(H):
    return all(w > 0 for w in hw(H))


def prim(H):
    g = 0
    for c in H:
        g = gcd(g, abs(c))
    return [c // g for c in H] if g > 1 else list(H)


def weights_of(ext1):
    ws = []
    for w, c in sorted((ext1 or {}).items()):
        if c > 0:
            ws.extend([tuple(w)] * c)
    return ws


def dual_rays(w1, w2):
    a, b = w1
    c, d = w2
    det = a * d - b * c
    if det not in (1, -1):
        return None
    return (d // det, (-c) // det), ((-b) // det, a // det)


def reconstruct(loci):
    if any(l['n_zero'] != 0 for l in loci):
        return {'ok': False, 'why': 'algun locus tiene n0>0'}
    cones = []
    for l in loci:
        ws = weights_of(l['ext1_weights'])
        if len(ws) != 2:
            return {'ok': False, 'why': f'{len(ws)} pesos en un locus'}
        rr = dual_rays(ws[0], ws[1])
        if rr is None:
            return {'ok': False, 'why': f'det!=+-1 en pesos {ws}'}
        cones.append(rr)
    rays = sorted({r for c in cones for r in c}, key=lambda v: atan2(v[1], v[0]))
    n = len(rays)
    if n != len(loci):
        return {'ok': False, 'why': f'{n} rayos vs {len(loci)} puntos'}
    for i in range(n):
        p, q = rays[i], rays[(i + 1) % n]
        if abs(p[0] * q[1] - p[1] * q[0]) != 1:
            return {'ok': False, 'why': f'conos consecutivos {p},{q} no lisos'}
    si = []
    for i in range(n):
        pr, cu, nx = rays[(i - 1) % n], rays[i], rays[(i + 1) % n]
        sx, sy = pr[0] + nx[0], pr[1] + nx[1]
        si.append(-sx // cu[0] if cu[0] != 0 else -sy // cu[1])
    if n == 3:
        ident = "P^2"
    elif n == 4:
        if all(s == 0 for s in si):
            ident = "F_0"
        else:
            neg = [s for s in si if s < 0]
            ident = f"F_{-neg[0]}" if len(neg) == 1 else f"4 rayos si={si}"
    else:
        ident = f"{n} rayos si={si}"
    return {'ok': True, 'rays': [list(r) for r in rays],
            'si': si, 'ident': ident}


def fmt(b):
    if not b:
        return "0"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


def pal(b):
    if not b:
        return True
    ks = sorted(b); mx = ks[-1]
    return all(b.get(d, 0) == b.get(mx - d, 0) for d in ks)


# ---------------- construir polarizaciones ----------------
cands = []


def add(H, tag):
    H = prim(H)
    if ample(H) and tuple(H) not in {tuple(h) for h, _ in cands}:
        cands.append((H, tag))


add([2, 3, 2], "-K (referencia)")

# pared H.D3 = y-x -> 0
for x in (10, 100, 500, 999):
    add([x, x + 1, x], "D3~0")
    add([x, x + 1, 2], "D3~0 & D1 chico")
    add([x, x + 1, x - 1], "D3~0")

# pared H.D4 = x-y+z -> 0
for x in (10, 100, 500, 999):
    for z in (10, 100, 500, 999):
        add([x, x + z - 1, z], "D4~0")

# pared H.D5 = y-z -> 0  (aqui c1.H = z-y -> 0)
for z in (10, 100, 500, 999):
    add([z, z + 1, z], "D5~0 (c1.H=-1)")
    add([z + 1, z + 2, z], "D5~0")
    add([2, z + 1, z], "D5~0 & D2 chico")

# pared H.D1 = z -> 0
for x in (10, 100, 500, 999):
    add([x, x + 1, 1], "D1~0")
    add([x, x + 2, 2], "D1~0")
    add([x, x + 2, 3], "D1~0")

# pared H.D2 = x -> 0
for z in (10, 100, 500, 999):
    add([1, z + 1, z], "D2~0")
    add([2, z + 2, z], "D2~0")
    add([3, z + 2, z], "D2~0")

# esquinas
add([999, 1000, 2], "esquina D3~0 & D1 chico")
add([2, 1000, 999], "esquina D5~0 & D2~0")
add([500, 999, 500], "D4~0 simetrico")
add([999, 1000, 999], "D3~0 & D5~0")
add([999, 1001, 3], "extremo")
add([3, 1001, 999], "extremo")
add([1, 2, 2], "chico")
add([2, 2 + 1, 1], "chico D1~0")

# asimetrias fuertes x vs z
for (x, z) in [(999, 2), (2, 999), (900, 10), (10, 900), (997, 5), (5, 997)]:
    y = max(x, z) + 1
    if y < x + z:
        add([x, y, z], "x/z asimetrico")
    add([x, x + z - 1, z], "x/z asimetrico D4~0")

# aleatorio 3 digitos
random.seed(7)
for _ in range(40):
    x = random.randint(100, 999)
    z = random.randint(100, 999)
    lo, hi = max(x, z) + 1, x + z - 1
    if lo <= hi:
        add([x, random.randint(lo, hi), z], "aleatorio")

cands.sort(key=lambda ht: (Fraction(ht[0][0], ht[0][1]), Fraction(ht[0][2], ht[0][1])))

print("=" * 104)
print("CASO (a):  dP7,  c1 = [0,0,-1] = -D5,  c2 = 1,  dim = 2")
print("=" * 104)
print(f"  c1^2 = {iv(C1,C1)}")
print(f"  cono amplio: x>0, z>0, y>x, y>z, y<x+z     (H.D = (z, x, y-x, x-y+z, y-z))")
print(f"  c1.H = z - y   (siempre < 0 en el cono, pues y > z)")
print(f"  {len(cands)} polarizaciones amplias primitivas a testear")
print()
print(f"  {'H':>18} {'H.D_i':>30} {'c1.H':>6} {'#loci':>6}  {'P_t':<20} {'modulo':<10} tag")
print("  " + "-" * 118)

rows = []
t0 = time.time()
for H, tag in cands:
    old = sys.stdout
    sys.stdout = io.StringIO()
    try:
        layers, betti, expdim, total = precompute_all_loci(RAYS, H, C1, C2, max_delta=MAXD)
    except Exception as ex:
        sys.stdout = old
        print(f"  {str(H):>18} ERROR {ex}")
        continue
    finally:
        sys.stdout = old

    loci = [en for L in layers for en in L['entries']]
    rec = reconstruct(loci)
    ident = rec['ident'] if rec['ok'] else "?"
    c1H = iv(C1, H)
    rows.append({'H': H, 'hw': hw(H), 'c1H': c1H, 'betti': betti,
                 'n': total, 'rec': rec, 'tag': tag})
    par = "" if c1H % 2 else " PAR"
    print(f"  {str(H):>18} {str(hw(H)):>30} {c1H:>6}{par:<4} {total:>6}  "
          f"{fmt(betti):<20} {ident:<10} {tag}")

print()
print(f"  tiempo {time.time()-t0:.1f}s")
print()

# ---------------- camaras ----------------
print("=" * 104)
print("CAMARAS por P_t")
print("=" * 104)
byb = {}
for r in rows:
    byb.setdefault(tuple(sorted(r['betti'].items())), []).append(r)
for key, ms in sorted(byb.items(), key=lambda kv: -len(kv[1])):
    b = dict(key)
    print()
    print(f"  P_t = {fmt(b)}    b_2 = {b.get(2,0)}   chi = {sum(b.values())}   "
          f"pal = {pal(b)}   #H = {len(ms)}")
    print(f"     #loci observados: {sorted({m['n'] for m in ms})}")
    idents = {}
    for m in ms:
        idents.setdefault(m['rec']['ident'] if m['rec']['ok'] else '?', []).append(m)
    for idn, group in sorted(idents.items(), key=lambda kv: -len(kv[1])):
        print(f"     modulo {idn}: {len(group)} polarizaciones")
        for m in group[:5]:
            print(f"        H={m['H']}  H.D={m['hw']}  ({m['tag']})")
        if len(group) > 5:
            print(f"        ... (+{len(group)-5})")

print()
print("=" * 104)
print("CAMARAS por TIPO DE MODULO reconstruido")
print("=" * 104)
byi = {}
for r in rows:
    byi.setdefault(r['rec']['ident'] if r['rec']['ok'] else f"no reconstruible ({r['rec'].get('why','')})", []).append(r)
for idn, ms in sorted(byi.items(), key=lambda kv: -len(kv[1])):
    print()
    print(f"  {idn}:  {len(ms)} polarizaciones")
    pts = {fmt(m['betti']) for m in ms}
    print(f"     P_t observados: {sorted(pts)}")
    if ms[0]['rec']['ok']:
        print(f"     rayos: {ms[0]['rec']['rays']}   si = {ms[0]['rec']['si']}")
    for m in ms[:6]:
        print(f"        H={m['H']}  H.D={m['hw']}  c1.H={m['c1H']}  ({m['tag']})")
    if len(ms) > 6:
        print(f"        ... (+{len(ms)-6})")

print()
print(f"  valores distintos de P_t: {len(byb)}")
print(f"  tipos distintos de modulo: {len(byi)}")

with open('chamber_case_a.json', 'w') as f:
    json.dump([{'H': r['H'], 'hw': r['hw'], 'c1H': r['c1H'],
                'betti': {str(d): v for d, v in r['betti'].items()},
                'n_loci': r['n'], 'rec': r['rec'], 'tag': r['tag']}
               for r in rows], f, indent=2)
print("  detalle en chamber_case_a.json")
