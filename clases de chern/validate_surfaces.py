"""
validate_surfaces.py — Valida que build_fan_from_rays devuelva una matriz de
interseccion CORRECTA para superficies generadas por blowups.

Test independiente: las autointersecciones D_i^2 se pueden calcular de DOS
formas que deben coincidir:
  (A) desde int_matrix y D_in_basis:  iv(D_i, D_i)
  (B) desde la geometria del abanico: n_{i-1} + n_{i+1} = -a_i * n_i  =>  D_i^2 = a_i

Si (A) != (B), la matriz de interseccion esta mal y todo lo que dependa de ella
(c1^2, dimension esperada, estabilidad) queda corrupto.

Tambien verifica:
  - relaciones lineales: sum_i <m, n_i> D_i = 0 para m en la base de M
  - existencia de H amplio via programacion lineal entera simple
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os
from itertools import product as iterproduct

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays


def blowup(rays, i):
    n = len(rays)
    a, b = rays[i], rays[(i + 1) % n]
    return rays[:i + 1] + [(a[0] + b[0], a[1] + b[1])] + rays[i + 1:]


def smooth_complete(rays):
    n = len(rays)
    if n < 3:
        return False
    for i in range(n):
        a, b = rays[i], rays[(i + 1) % n]
        if a[0] * b[1] - a[1] * b[0] != 1:   # orientacion positiva Y liso
            return False
    return True


def geom_selfints(rays):
    """D_i^2 desde el abanico: n_{i-1} + n_{i+1} = -a_i n_i."""
    n = len(rays)
    out = []
    for i in range(n):
        pr, cu, nx = rays[(i - 1) % n], rays[i], rays[(i + 1) % n]
        sx, sy = pr[0] + nx[0], pr[1] + nx[1]
        if cu[0] != 0:
            if sx % cu[0] != 0:
                return None
            a = -sx // cu[0]
            if cu[1] != 0 and sy != -a * cu[1]:
                return None
        else:
            if sy % cu[1] != 0:
                return None
            a = -sy // cu[1]
        out.append(a)
    return out


def find_ample(D_in_basis, iv, k, e, limit=8):
    """Busca H amplio incrementando el rango de coeficientes."""
    for L in (2, 3, 4, 6, 8, 12):
        if L > limit and L > 4:
            pass
        for co in iterproduct(range(1, L + 1), repeat=k):
            if max(co) != L and L > 2:
                continue
            H = list(co)
            if all(iv(H, D_in_basis[i]) > 0 for i in range(e)):
                return H
    # intento: -K y multiplos
    negK = [sum(D_in_basis[i][j] for i in range(e)) for j in range(k)]
    for mult in (1, 2, 3):
        H = [mult * c for c in negK]
        if all(c > 0 for c in H) and all(iv(H, D_in_basis[i]) > 0 for i in range(e)):
            return H
    # intento: suma de todas las clases D_i (siempre efectivo, a veces amplio)
    S = [sum(D_in_basis[i][j] for i in range(e)) for j in range(k)]
    for mult in (1, 2, 3, 5):
        H = [mult * c for c in S]
        if all(iv(H, D_in_basis[i]) > 0 for i in range(e)):
            return H
    return None


def validate(rays, tag):
    e = len(rays)
    print(f"--- {tag}  e={e}  rayos={rays}")

    if not smooth_complete(rays):
        print("    *** no es abanico liso completo con orientacion positiva")
        return None

    geo = geom_selfints(rays)
    if geo is None:
        print("    *** autointersecciones geometricas no enteras")
        return None

    try:
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    except AssertionError as ex:
        print(f"    *** build_fan_from_rays fallo: {ex}")
        return None

    k = len(fan.pic_basis)

    def iv(d1, d2):
        return sum(d1[a] * d2[b] * int_matrix[a][b]
                   for a in range(k) for b in range(k))

    alg = [iv(D_in_basis[i], D_in_basis[i]) for i in range(e)]

    print(f"    D_i^2 geometrico  = {geo}")
    print(f"    D_i^2 algebraico  = {alg}")
    match = (geo == alg)
    print(f"    coinciden: {'SI' if match else '*** NO -> int_matrix CORRUPTA ***'}")

    # relaciones lineales: sum_i n_i[c] * D_i = 0
    ok_rel = True
    for c in (0, 1):
        tot = [sum(rays[i][c] * D_in_basis[i][j] for i in range(e)) for j in range(k)]
        if any(t != 0 for t in tot):
            ok_rel = False
    print(f"    relaciones lineales sum n_i[c] D_i = 0: {'OK' if ok_rel else '*** FALLAN'}")

    H = find_ample(D_in_basis, iv, k, e)
    if H is None:
        print(f"    H amplio: NO encontrado")
    else:
        print(f"    H amplio = {H},  H.D_i = {[iv(H, D_in_basis[i]) for i in range(e)]}")

    return {'ok': match and ok_rel, 'rays': rays, 'e': e, 'k': k,
            'geo': geo, 'H': H, 'tag': tag}


print("=" * 86)
print("VALIDACION de superficies: int_matrix vs geometria del abanico")
print("=" * 86)
print()

print("### 1) superficies estandar (control) ###")
STD = [
    ("P2", [(1, 0), (0, 1), (-1, -1)]),
    ("F0", [(1, 0), (0, 1), (-1, 0), (0, -1)]),
    ("F1", [(1, 0), (0, 1), (-1, 1), (0, -1)]),
    ("dP7", [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]),
    ("dP6", [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]),
    ("dP5", [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]),
]
good_std = []
for tag, rays in STD:
    r = validate(rays, tag)
    if r and r['ok']:
        good_std.append(r)
    print()

print()
print("### 2) superficies por blowup, ordenadas ciclicamente ###")
# Clave: los rayos deben estar ordenados por ANGULO para que
# build_fan_from_rays (que asume cones (i,i+1)) sea correcto.
from math import atan2


def cyclic(rays):
    return sorted(set(rays), key=lambda v: atan2(v[1], v[0]))


P2 = [(1, 0), (0, 1), (-1, -1)]


def grow(start, target, tag):
    """Blowups sucesivos manteniendo orden ciclico, eligiendo el cono que
    mantiene las autointersecciones menos negativas."""
    r = cyclic(start)
    res = []
    while len(r) < target:
        best, best_min = None, None
        for i in range(len(r)):
            cand = cyclic(blowup(r, i))
            if not smooth_complete(cand):
                continue
            g = geom_selfints(cand)
            if g is None:
                continue
            if best_min is None or min(g) > best_min:
                best, best_min = cand, min(g)
        if best is None:
            break
        r = best
        res.append((f"{tag}_e{len(r)}", list(r)))
    return res


cands = []
cands += grow(P2, 12, "blowP2")
cands += grow([(1, 0), (0, 1), (-1, 1), (0, -1)], 12, "blowF1")
cands += grow([(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)], 12, "blowdP5")

good = []
for tag, rays in cands:
    r = validate(rays, tag)
    if r and r['ok'] and r['H'] is not None:
        good.append(r)
    print()

print("=" * 86)
print("RESUMEN")
print("=" * 86)
print(f"  estandar validas: {len(good_std)}/{len(STD)}")
print(f"  por blowup validas con H amplio: {len(good)}/{len(cands)}")
print()
if good:
    print("  superficies utilizables (e, tag, min autointerseccion, H):")
    for r in sorted(good, key=lambda x: x['e']):
        print(f"    e={r['e']:>2}  {r['tag']:<16} min(D^2)={min(r['geo']):>3}  H={r['H']}")

    import json
    with open('valid_surfaces.json', 'w') as f:
        json.dump([{'tag': r['tag'], 'e': r['e'], 'rays': [list(x) for x in r['rays']],
                    'H': r['H'], 'selfints': r['geo']} for r in good], f, indent=2)
    print()
    print("  guardadas en valid_surfaces.json")
