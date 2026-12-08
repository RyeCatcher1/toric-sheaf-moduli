"""
chambers_iterative.py — Subdivison COMPLETA del cono amplio en camaras GIT,
iterativa: se agregan paredes solo cuando son necesarias.

Algoritmo:
  1. Arranca con las facetas del cono amplio (5 hiperplanos).
  2. Enumera las regiones (camaras) de la disposicion de hiperplanos actual.
  3. Para cada camara sin H calculado, elige un punto interior.
  4. Calcula los VBs estables para ese H → obtiene puntos fijos.
  5. Cada punto fijo genera sus inecuaciones de estabilidad.
  6. Si alguna inecuacion es una pared NUEVA que subdivide una camara existente,
     la agrega y vuelve a 2.
  7. Para cuando no aparecen paredes nuevas.

En Pic rank 3 (R^3 proyectivizado a R^2), las camaras son poligonos convexos
y todo es finito y exacto.

Superficie: dP7, c1 = [0,0,-1], c2 = 1.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io
from math import gcd
from fractions import Fraction
from itertools import product as iterproduct, combinations
import numpy as np

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

from betti_general import build_fan_from_rays, compute_betti

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
C1 = [0, 0, -1]
C2 = 1
MAX_DELTA = 5

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)


def iv(a, b):
    return sum(a[i] * b[j] * int_matrix[i][j] for i in range(k) for j in range(k))


# Funcional: H -> H.V  como vector en R^k tal que dot(f, H) = H.V
def functional(V):
    return tuple(sum(int_matrix[j][l] * V[l] for l in range(k)) for j in range(k))


def hw(H):
    return [iv(H, D_in_basis[i]) for i in range(e)]


def ample(H):
    return all(x > 0 for x in hw(H))


def prim(v):
    g = 0
    for c in v:
        g = gcd(g, abs(int(c)))
    return tuple(int(c) // g for c in v) if g > 1 else tuple(int(c) for c in v)


# ============ Representacion de hiperplanos y regiones ============
# Un hiperplano en R^k: f.H = 0 con f = (f1,...,fk).
# Una region se identifica por su vector de signos: sign(f.H) para cada hiperplano.
# sign = +1, -1 (no 0: estamos en el interior de una camara).

# Los hiperplanos del cono amplio (facetas): H.D_i > 0
facets = [functional(D_in_basis[i]) for i in range(e)]


def sign_vector(H, walls):
    """Vector de signos de H respecto a una lista de paredes."""
    return tuple(1 if sum(f[j]*H[j] for j in range(k)) > 0
                 else (-1 if sum(f[j]*H[j] for j in range(k)) < 0 else 0)
                 for f in walls)


def is_ample_sign(sv, n_facets):
    """Las primeras n_facets entradas deben ser +1 (cono amplio)."""
    return all(s == 1 for s in sv[:n_facets])


def find_point_in_region(sv, walls):
    """Busca un punto H entero en la region definida por el vector de signos sv.
    Fuerza bruta con coeficientes crecientes."""
    for L in range(1, 200):
        for H in iterproduct(range(-L, L+1), repeat=k):
            if any(c == 0 for c in H) and not ample(list(H)):
                continue
            if sign_vector(list(H), walls) == sv:
                # Verificar c1.H impar
                if iv(C1, list(H)) % 2 != 0:
                    return list(H)
        # Si no encontramos con c1.H impar, acepta par y avisa
        for H in iterproduct(range(-L, L+1), repeat=k):
            if sign_vector(list(H), walls) == sv and ample(list(H)):
                return list(H)
    return None


def get_stability_walls_for_H(H):
    """Para un H dado, busca todos los VBs estables y devuelve las paredes
    GIT que podrian subdividir mas el cono."""
    # Buscar todos los candidatos con c1/c2 correctos (independiente de H)
    # y extraer las paredes de sus grupos
    new_walls = set()
    
    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        from betti_general import search_stable, build_fan_from_rays as bfr
        fan2, Dib, im = bfr(RAYS)
        results = search_stable(fan2, Dib, im, C1, H, MAX_DELTA)
    except Exception:
        pass
    finally:
        sys.stdout = told
    
    # De los resultados, extraer las paredes de estabilidad
    vbs_c2 = [v for v in results if v['c2'] == C2]
    
    for vb in vbs_c2:
        pat = vb['pattern']
        deltas = vb['deltas']
        if pat in (None, 'single') or not isinstance(pat, tuple):
            continue
        tot = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
        for g in pat:
            Vg = [tot[j] - 2*sum(deltas[i]*D_in_basis[i][j] for i in g) for j in range(k)]
            if all(x == 0 for x in Vg):
                continue
            f = functional(Vg)
            # Normalizar
            fp = prim(f)
            fn = prim(tuple(-x for x in f))
            new_walls.add(min(fp, fn))
    
    # Tambien incluir las paredes de candidatos que NO son estables para este H
    # (podrian volverse estables en otra camara)
    # Para eso enumeramos TODOS los candidatos con c1/c2 correctos
    for deltas in iterproduct(range(0, MAX_DELTA+1), repeat=e):
        if sum(deltas) == 0:
            continue
        A = [0, 0] + [0]*(e-2)
        ok = True
        for j in range(k):
            num = -(C1[j] + deltas[0]*D_in_basis[0][j] + deltas[1]*D_in_basis[1][j] + deltas[j+2])
            if num % 2:
                ok = False
                break
            A[j+2] = num // 2
        if not ok:
            continue
        active = [i for i in range(e) if deltas[i] > 0]
        if len(active) < 2:
            continue
        # Generar patrones
        def rgs(n):
            def h(c, mx):
                if len(c) == n:
                    yield list(c)
                    return
                for v in range(mx+1):
                    c.append(v)
                    yield from h(c, max(mx, v+1))
                    c.pop()
            yield from h([], 0)
        
        for rg in rgs(len(active)):
            gr = {}
            for idx, val in enumerate(rg):
                gr.setdefault(val, []).append(active[idx])
            pat = tuple(frozenset(g) for g in gr.values())
            if len(pat) < 2:
                continue
            # Chequear c2
            # (simplificado: solo extraer la pared, no chequear c2 aca)
            tot = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
            for g in pat:
                Vg = [tot[j] - 2*sum(deltas[i]*D_in_basis[i][j] for i in g) for j in range(k)]
                if all(x == 0 for x in Vg):
                    continue
                f = functional(Vg)
                fp = prim(f)
                fn = prim(tuple(-x for x in f))
                new_walls.add(min(fp, fn))
    
    return new_walls, vbs_c2


# ============ Algoritmo iterativo ============
print("=" * 90)
print("SUBDIVISION ITERATIVA DEL CONO AMPLIO")
print(f"dP7, c1={C1}, c2={C2}, max_delta={MAX_DELTA}")
print("=" * 90)

# Paredes iniciales: solo las facetas del cono amplio
all_walls = list(facets)  # como tuplas
n_facets = len(all_walls)

# Agregar TODAS las paredes GIT de una vez (es barato, solo aritmetica)
print("Enumerando TODAS las paredes GIT posibles...")
all_git_walls = set()
for deltas in iterproduct(range(0, MAX_DELTA+1), repeat=e):
    if sum(deltas) == 0:
        continue
    A = [0, 0] + [0]*(e-2)
    ok = True
    for j in range(k):
        num = -(C1[j] + deltas[0]*D_in_basis[0][j] + deltas[1]*D_in_basis[1][j] + deltas[j+2])
        if num % 2:
            ok = False
            break
        A[j+2] = num // 2
    if not ok:
        continue
    active = [i for i in range(e) if deltas[i] > 0]
    if len(active) < 2:
        continue
    tot = [sum(deltas[i]*D_in_basis[i][j] for i in range(e)) for j in range(k)]
    # Solo generar las paredes de cada subconjunto posible de active
    for size in range(1, len(active)):
        for g in combinations(active, size):
            Vg = [tot[j] - 2*sum(deltas[i]*D_in_basis[i][j] for i in g) for j in range(k)]
            if all(x == 0 for x in Vg):
                continue
            f = functional(Vg)
            fp = prim(f)
            fn = prim(tuple(-x for x in f))
            all_git_walls.add(min(fp, fn))

print(f"  {len(all_git_walls)} paredes GIT distintas (de TODOS los candidatos)")

# Filtrar: solo las que cruzan el cono amplio
# Un hiperplano cruza el cono si cambia de signo sobre los vertices del cono
# Los vertices del cono amplio en R^k: intersecciones de k-1 facetas
cone_vertices = []
for combo in combinations(range(e), k-1):
    # Resolver sistema f_{combo[0]}.H = 0, ..., f_{combo[k-2]}.H = 0
    A_mat = np.array([facets[i] for i in combo], dtype=float)
    if A_mat.shape[0] < k-1:
        continue
    # Solucion: kernel de A_mat (1-dimensional si rango = k-1)
    if np.linalg.matrix_rank(A_mat) < k-1:
        continue
    # Completar con una fila para hacer cuadrada y resolver
    # Mas simple: usar SVD
    U, S, Vt = np.linalg.svd(A_mat)
    null = Vt[-1]  # ultimo vector de Vt es el kernel
    # Chequear que este en el cono (todas las facetas >= 0)
    vals = [sum(facets[i][j]*null[j] for j in range(k)) for i in range(e)]
    if all(v >= -1e-10 for v in vals) and any(v > 1e-10 for v in vals):
        cone_vertices.append(null / np.linalg.norm(null))
    elif all(v <= 1e-10 for v in vals) and any(v < -1e-10 for v in vals):
        cone_vertices.append(-null / np.linalg.norm(null))

print(f"  {len(cone_vertices)} vertices del cono amplio (como direcciones)")

relevant = []
for f in all_git_walls:
    vals = [sum(f[j]*v[j] for j in range(k)) for v in cone_vertices]
    if vals and min(vals) < -1e-10 and max(vals) > 1e-10:
        relevant.append(f)

print(f"  {len(relevant)} paredes RELEVANTES (cruzan el cono amplio)")
print()

# Agregar las relevantes a la lista de paredes
for f in relevant:
    if f not in all_walls and tuple(-x for x in f) not in [tuple(w) for w in all_walls]:
        all_walls.append(f)

print(f"Total hiperplanos (facetas + paredes GIT): {len(all_walls)}")

# Enumerar regiones: muestrear muchos H y clasificar por vector de signos
print("\nEnumerando camaras por muestreo denso...")
regions = {}  # sv -> H representante
import random
rnd = random.Random(42)
# Primero puntos con coordenadas chicas
for H in iterproduct(range(1, 12), repeat=k):
    H = list(H)
    if not ample(H):
        continue
    sv = sign_vector(H, all_walls)
    if sv not in regions:
        regions[sv] = H
# Luego aleatorios
for _ in range(5000):
    H = [rnd.randint(1, 200) for _ in range(k)]
    if ample(H):
        sv = sign_vector(H, all_walls)
        if sv not in regions:
            regions[sv] = H

print(f"  {len(regions)} camaras detectadas")
print()

# Para cada camara, calcular Betti (con c1.H impar si posible)
print("=" * 90)
print("CALCULO POR CAMARA")
print("=" * 90)

from moduli_viewer_general import precompute_all_loci
from math import atan2


def weights_of(ext1):
    ws = []
    for w, c in sorted((ext1 or {}).items()):
        if c > 0:
            ws.extend([tuple(w)] * c)
    return ws


def selfints(rr):
    n = len(rr)
    out = []
    for i in range(n):
        pr, cu, nx = rr[(i-1) % n], rr[i], rr[(i+1) % n]
        sx, sy = pr[0]+nx[0], pr[1]+nx[1]
        if cu[0] != 0:
            if sx % cu[0]: return None
            a = -sx//cu[0]
            if sy != -a*cu[1]: return None
        else:
            if sy % cu[1]: return None
            a = -sy//cu[1]
            if sx != -a*cu[0]: return None
        out.append(a)
    return out


def dual_rays_fn(w1, w2):
    a, b = w1; c, d = w2
    det = a*d - b*c
    if det not in (1, -1):
        return None
    return (d//det, (-c)//det), ((-b)//det, a//det)


def reconstruct(loci):
    if not loci or any(l['n_zero'] != 0 for l in loci):
        return "no recon"
    cn = []
    for l in loci:
        ws = weights_of(l['ext1_weights'])
        if len(ws) != 2:
            return "no recon"
        rr = dual_rays_fn(ws[0], ws[1])
        if rr is None:
            return "no recon"
        cn.append(rr)
    rr = sorted({x for c in cn for x in c}, key=lambda v: atan2(v[1], v[0]))
    n = len(rr)
    if n != len(loci):
        return "no recon"
    for i in range(n):
        p, q = rr[i], rr[(i+1) % n]
        if abs(p[0]*q[1]-p[1]*q[0]) != 1:
            return "no recon"
    if {frozenset(c) for c in cn} != {frozenset((rr[i], rr[(i+1) % n])) for i in range(n)}:
        return "no recon"
    si = selfints(rr)
    if si is None:
        return "no recon"
    if n == 3:
        return "P^2"
    elif n == 4:
        if all(s == 0 for s in si):
            return "F_0"
        neg = [s for s in si if s < 0]
        return f"F_{-neg[0]}" if len(neg) == 1 else f"4rayos si={si}"
    return f"{n}rayos si={si}"


def fmt(b):
    if not b:
        return "vacio"
    return " + ".join(str(b[d]) if d == 0 else (f"t^{d}" if b[d] == 1 else f"{b[d]}t^{d}")
                      for d in sorted(b))


results = []
for i, (sv, H) in enumerate(sorted(regions.items(), key=lambda kv: sum(kv[1]))):
    c1H = iv(C1, H)
    if c1H % 2 == 0:
        # Intentar perturbar para hacer impar
        for di in range(k):
            Hp = list(H); Hp[di] += 1
            if ample(Hp) and iv(C1, Hp) % 2 != 0 and sign_vector(Hp, all_walls) == sv:
                H = Hp; c1H = iv(C1, H); break
    
    told = sys.stdout
    sys.stdout = io.StringIO()
    try:
        layers, betti, _, total = precompute_all_loci(RAYS, H, C1, C2, max_delta=MAX_DELTA)
    except Exception as ex:
        sys.stdout = told
        results.append({'sv': sv, 'H': H, 'P_t': 'ERROR', 'moduli': '?',
                        'n_loci': 0, 'c1H': c1H})
        continue
    finally:
        sys.stdout = told
    
    loci = [en for L in layers for en in L['entries']]
    mod = reconstruct(loci)
    pt = fmt(betti)
    par = "PAR" if c1H % 2 == 0 else ""
    
    results.append({'sv': sv, 'H': H, 'P_t': pt, 'moduli': mod,
                    'n_loci': len(loci), 'c1H': c1H,
                    'loci': [{'pesos': weights_of(en['ext1_weights']),
                              'n_i': en['n_i']} for en in loci]})
    
    print(f"  Camara {i+1}/{len(regions)}: H={H} H.D={hw(H)} c1.H={c1H}{par}")
    print(f"     #loci={len(loci)}  P_t = {pt}  modulo = {mod}")

print()
print("=" * 90)
print("RESUMEN")
print("=" * 90)
from collections import Counter
by_mod = Counter(r['moduli'] for r in results)
print(f"  {len(results)} camaras, tipos:")
for mod, n in by_mod.most_common():
    print(f"     {mod:<20} {n}")
print()
print(f"  paredes relevantes: {len(relevant)}")
for f in relevant:
    # Escribir como ecuacion
    terms = []
    for j, (var, c) in enumerate(zip(['a','b','c'], f)):
        if c == 0: continue
        terms.append(f"{c}{var}" if abs(c) != 1 else (var if c > 0 else f"-{var}"))
    print(f"     {' + '.join(terms).replace('+ -', '- ')} = 0")

import json
with open('chambers_iterative.json', 'w') as out:
    json.dump({'rays': [list(r) for r in RAYS], 'c1': C1, 'c2': C2,
               'n_facets': n_facets, 'relevant_walls': [list(f) for f in relevant],
               'all_walls': [list(f) for f in all_walls],
               'n_regions': len(regions),
               'results': [{'H': r['H'], 'P_t': r['P_t'], 'moduli': r['moduli'],
                            'n_loci': r['n_loci'], 'c1H': r['c1H']}
                           for r in results]}, out, indent=2)
print("\n  guardado en chambers_iterative.json")
