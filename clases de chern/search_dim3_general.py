"""
search_dim3_general.py — Buscar moduli dim=3 con >=3 cámaras no vacías
sobre superficies tóricas generales (dP7, S5a, S5b, etc.)

dim M = 4c2 - c1^2 - 3 = 3  =>  4c2 = c1^2 + 6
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
from itertools import product as iterproduct, combinations

sys.path.insert(0, '.')
sys.path.insert(0, 'calculo_numeros_de_betti')

from toric_cert import surface_data, run_case, prim, sign_vec, find_H_odd
from betti_general import build_fan_from_rays

MAX_DELTA = 3  # keep fast


def enum_candidates(sd, c1, c2, maxd):
    D, iv, e, k = sd['D'], sd['iv'], sd['e'], sd['k']
    cones_f = sd['fan'].cones

    def gen_pats(active):
        n = len(active)
        if n < 2:
            return []
        def rgs(m):
            def h(c, mx):
                if len(c) == m:
                    yield list(c); return
                for v in range(mx + 1):
                    c.append(v); yield from h(c, max(mx, v + 1)); c.pop()
            yield from h([], 0)
        res, seen = [], set()
        for rg in rgs(n):
            gr = {}
            for i, v in enumerate(rg):
                gr.setdefault(v, []).append(active[i])
            pat = tuple(frozenset(g) for g in gr.values())
            if frozenset(pat) not in seen:
                seen.add(frozenset(pat)); res.append(pat)
        return res

    out = []
    for deltas in iterproduct(range(maxd + 1), repeat=e):
        if sum(deltas) == 0:
            continue
        A = [0, 0] + [0] * (e - 2)
        ok = True
        for j in range(k):
            num = -(c1[j] + deltas[0]*D[0][j] + deltas[1]*D[1][j] + deltas[j+2])
            if num % 2:
                ok = False; break
            A[j + 2] = num // 2
        if not ok:
            continue
        A = tuple(A)
        ch1 = [0]*k
        for i in range(e):
            w = 2*A[i] + deltas[i]
            for j in range(k):
                ch1[j] -= w * D[i][j]
        if ch1 != list(c1):
            continue

        for pat in gen_pats([i for i in range(e) if deltas[i] > 0]):
            def same_line(r1, r2):
                return any(r1 in g and r2 in g for g in pat)
            pi = sum(deltas[r1]*deltas[r2] for (r1, r2) in cones_f
                     if not same_line(r1, r2))
            Dc = [sum(deltas[i]*D[i][j] for i in range(e)) for j in range(k)]
            num = 4*pi - iv(Dc, Dc) + iv(ch1, ch1)
            if num % 4:
                continue
            if num // 4 != c2:
                continue
            out.append({'A': A, 'deltas': deltas, 'pat': pat})
    return out


def compute_walls(sd, cands):
    D, e, k, M = sd['D'], sd['e'], sd['k'], sd['M']
    walls = set()
    for cd in cands:
        deltas, pat = cd['deltas'], cd['pat']
        tot = [sum(deltas[i]*D[i][j] for i in range(e)) for j in range(k)]
        for g in pat:
            Vg = [tot[j] - 2*sum(deltas[i]*D[i][j] for i in g) for j in range(k)]
            if all(x == 0 for x in Vg):
                continue
            f = tuple(sum(M[j][l]*Vg[l] for l in range(k)) for j in range(k))
            fp = tuple(prim(list(f)))
            fn = tuple(prim([-x for x in f]))
            walls.add(min(fp, fn))
    return walls


def relevant_walls_rank3(walls, vertices):
    rel = []
    for f in walls:
        al = f[0]; bl = f[1] - f[0]; gl = f[2] - f[0]
        vals = [al + bl*p[0] + gl*p[1] for p in vertices]
        if vals and min(vals) < -1e-9 and max(vals) > 1e-9:
            rel.append(f)
    return rel


def cone_section_rank3(sd):
    D, e, k, M = sd['D'], sd['e'], sd['k'], sd['M']
    facets = [tuple(sum(M[j][l]*D[i][l] for l in range(k)) for j in range(k))
              for i in range(e)]
    from math import atan2
    ineqs = [(f[0], f[1]-f[0], f[2]-f[0]) for f in facets]
    verts = []
    for i, j in combinations(range(len(ineqs)), 2):
        ai, bi, gi = ineqs[i]
        aj, bj, gj = ineqs[j]
        det = bi*gj - bj*gi
        if det == 0:
            continue
        u = (ai*gj - aj*gi) / (-det)
        v = (ai*bj - aj*bi) / det
        if all(al + bl*u + gl*v >= -1e-9 for (al, bl, gl) in ineqs):
            if not any(abs(u-p[0])<1e-7 and abs(v-p[1])<1e-7 for p in verts):
                verts.append((u, v))
    if verts:
        cu = sum(p[0] for p in verts)/len(verts)
        cv = sum(p[1] for p in verts)/len(verts)
        verts.sort(key=lambda p: atan2(p[1]-cv, p[0]-cu))
    return verts, facets


def count_nonempty_chambers(sd, c1, cands, relevant, facets):
    D, iv, e, k, M = sd['D'], sd['iv'], sd['e'], sd['k'], sd['M']
    all_walls = list(facets) + list(relevant)

    regions = {}
    for co in iterproduct(range(1, 10), repeat=k):
        H = list(co)
        if not all(iv(H, D[i]) > 0 for i in range(e)):
            continue
        sv = sign_vec(H, all_walls)
        if 0 in sv[e:]:
            continue
        if sv not in regions or sum(H) < sum(regions[sv]):
            regions[sv] = H

    # Move to c1·H odd
    fixed = {}
    for sv, H in regions.items():
        H2 = find_H_odd(H, all_walls, c1, iv)
        if H2 is not None:
            fixed[sv] = H2

    # For each chamber count stable bundles
    from betti_general import search_stable, build_bundle
    n_nonempty = 0
    chamber_info = []
    for sv, H in fixed.items():
        old = sys.stdout; sys.stdout = io.StringIO()
        vbs = [v for v in search_stable(sd['fan'], D, M, c1, H, MAX_DELTA) if v['c2'] == (iv(c1,c1)+6)//4]
        sys.stdout = old
        n = len(vbs)
        if n > 0:
            n_nonempty += 1
        chamber_info.append({'H': H, 'n_stable': n, 'c1H': iv(c1, H)})

    return n_nonempty, len(fixed), chamber_info


# =========================================================================

SURFACES = {
    'dP7': [(1,0),(0,1),(-1,0),(-1,-1),(0,-1)],
    'S5a': [(1,0),(0,1),(-1,1),(-1,0),(-1,-1)],
    'S5b': [(1,0),(0,1),(-1,1),(-1,0),(0,-1)],
    'S5c': [(1,0),(0,1),(-1,2),(-1,1),(0,-1)],
}

print("Buscando moduli dim=3 con >=3 cámaras no vacías (Pic rank 3)")
print("="*70)
print()

results = []
for surf_name, rays in SURFACES.items():
    sd = surface_data(rays)
    k, iv, D, e = sd['k'], sd['iv'], sd['D'], sd['e']
    if k != 3:
        continue
    print(f"--- {surf_name}: rayos={rays}, si={sd['si']} ---")

    # Generate c1 candidates
    for c1t in iterproduct(range(-3, 4), repeat=k):
        if all(v == 0 for v in c1t):
            continue
        c1 = list(c1t)
        c1sq = iv(c1, c1)
        num = c1sq + 6
        if num % 4 != 0:
            continue
        c2 = num // 4
        if c2 < 1 or c2 > 4:
            continue
        # Check c1 not 2-divisible (so c1·H can be odd)
        if all(iv(c1, [1 if j==i else 0 for j in range(k)]) % 2 == 0 for i in range(k)):
            continue

        # Paredes numericas EXHAUSTIVAS (numerical_walls_v2), no el viejo
        # "donde se desestabiliza un fibrado".
        from chambers_general import numerical_walls
        verts, facets_raw = cone_section_rank3(sd)
        facets = [tuple(sum(sd['M'][j][l]*D[i][l] for l in range(k)) for j in range(k))
                  for i in range(e)]
        if not verts:
            continue
        relevant = numerical_walls(sd, c1, c2)
        if len(relevant) < 3:
            continue

        # Count non-empty chambers
        n_nonempty, n_total, ch_info = count_nonempty_chambers(sd, c1, None, relevant, facets)

        if n_nonempty >= 3:
            print(f"  *** {surf_name} c1={c1} c2={c2}: "
                  f"{len(relevant)} paredes numericas, "
                  f"{n_nonempty}/{n_total} cámaras no vacías ***")
            for ch in ch_info:
                if ch['n_stable'] > 0:
                    print(f"      H={ch['H']} c1·H={ch['c1H']} #estables={ch['n_stable']}")
            results.append({
                'surface': surf_name, 'rays': rays, 'c1': c1, 'c2': c2,
                'n_relevant': len(relevant), 'n_nonempty': n_nonempty,
                'chambers': ch_info
            })
            print()

print()
print("="*70)
print(f"TOTAL: {len(results)} casos con >= 3 cámaras no vacías")
for r in results:
    print(f"  {r['surface']} c1={r['c1']} c2={r['c2']}: "
          f"{r['n_relevant']} paredes, {r['n_nonempty']} no vacías")
