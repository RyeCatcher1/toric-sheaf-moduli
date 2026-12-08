"""
grid_chambers.py — ETAPA 2: imagen de 10x10 conos amplios con sus camaras,
etiquetando el tipo de superficie torica del moduli en cada region (o vacio).

Metodo (el iterativo que ya validamos):
  1. Cono amplio = {H : H.D_i > 0}. Se proyectiviza cortando con sum coords = 1.
  2. Se enumeran los candidatos (A,Delta,patron) con c1 y c2 EXACTOS.
     (Filtrar por c2 es esencial: sin eso entran cientos de paredes espurias.)
  3. Cada grupo g de cada candidato da una pared GIT H.V_g = 0, lineal en H.
     Solo se dibujan las que CRUZAN el cono amplio.
  4. Se calcula el moduli en un punto interior de cada region y se etiqueta.

Solo Pic rank 3 (para que la seccion sea 2D y dibujable).
Solo c1.H impar (moduli fino).

Salida: plots/grid_chambers.png
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io, json, math
from math import gcd, atan2
from fractions import Fraction
from itertools import product as iterproduct, combinations

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np

from toric_cert import surface_data, run_case, selfints, prim, find_H_odd, sign_vec

OUTDIR = 'plots'
os.makedirs(OUTDIR, exist_ok=True)

MD_MIN, MD_MAX = 3, 5
MAX_DELTA_ENUM = 4      # para enumerar candidatos y extraer paredes


# ---------- casos: (nombre, rayos, c1, c2) con Pic rank 3 ----------
def make_cases():
    dP7 = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    S5a = [(1, 0), (0, 1), (-1, 1), (-1, 0), (-1, -1)]
    S5b = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1)]
    S5c = [(1, 0), (0, 1), (-1, 2), (-1, 1), (0, -1)]
    cases = []
    for nm, rays in (('dP7', dP7), ('S5a', S5a), ('S5b', S5b), ('S5c', S5c)):
        sd = surface_data(rays)
        k, iv = sd['k'], sd['iv']
        if k != 3:
            continue
        seen = set()
        for c1t in iterproduct(range(-2, 3), repeat=k):
            if all(v == 0 for v in c1t):
                continue
            # c1 ∈ 2*Pic(X)  =>  c1.H es par para TODO H, el moduli nunca es
            # fino y la enumeracion de puntos fijos da resultados espurios.
            # (La forma de interseccion es unimodular, asi que "c1.L par para
            #  toda L de la base" es exactamente c1 ∈ 2*Pic(X).)
            if all(iv(list(c1t), [1 if j == i else 0 for j in range(k)]) % 2 == 0
                   for i in range(k)):
                continue
            c1 = list(c1t)
            sq = iv(c1, c1)
            for c2 in (1, 2):
                if 4 * c2 - sq - 3 != 2:
                    continue
                key = (nm, tuple(c1), c2)
                if key in seen:
                    continue
                seen.add(key)
                cases.append({'name': nm, 'rays': rays, 'sd': sd,
                              'c1': c1, 'c2': c2, 'c1sq': sq})
    return cases


# ---------- candidatos con c1 y c2 exactos ----------
def enum_candidates(sd, c1, c2, maxd):
    D, iv, e, k = sd['D'], sd['iv'], sd['e'], sd['k']
    cones_f = sd['fan'].cones
    out = []

    def pi_of(deltas, pat):
        same = lambda r1, r2: any(r1 in g and r2 in g for g in pat)
        return sum(deltas[r1] * deltas[r2] for (r1, r2) in cones_f
                   if not same(r1, r2))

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

    for deltas in iterproduct(range(maxd + 1), repeat=e):
        if sum(deltas) == 0:
            continue
        A = [0, 0] + [0] * (e - 2)
        ok = True
        for j in range(k):
            num = -(c1[j] + deltas[0] * D[0][j] + deltas[1] * D[1][j] + deltas[j + 2])
            if num % 2:
                ok = False; break
            A[j + 2] = num // 2
        if not ok:
            continue
        A = tuple(A)
        for pat in gen_pats([i for i in range(e) if deltas[i] > 0]):
            # c1 y c2 via la identidad verificada: Delta^2 = 4pi - disc
            ch1 = [0] * k
            for i in range(e):
                w = 2 * A[i] + deltas[i]
                for j in range(k):
                    ch1[j] -= w * D[i][j]
            if ch1 != list(c1):
                continue
            pi = pi_of(deltas, pat)
            Dc = [sum(deltas[i] * D[i][j] for i in range(e)) for j in range(k)]
            # Delta^2 = 4pi - (4c2 - c1^2)  =>  c2 = (4pi - Delta^2 + c1^2)/4
            num = 4 * pi - iv(Dc, Dc) + iv(ch1, ch1)
            if num % 4:
                continue
            if num // 4 != c2:
                continue
            out.append({'A': A, 'deltas': deltas, 'pat': pat})
    return out


def functional(sd, V):
    M, k = sd['M'], sd['k']
    return tuple(sum(M[j][l] * V[l] for l in range(k)) for j in range(k))


def walls_of(sd, cands):
    D, e, k = sd['D'], sd['e'], sd['k']
    ws = set()
    for cd in cands:
        deltas, pat = cd['deltas'], cd['pat']
        tot = [sum(deltas[i] * D[i][j] for i in range(e)) for j in range(k)]
        for g in pat:
            Vg = [tot[j] - 2 * sum(deltas[i] * D[i][j] for i in g) for j in range(k)]
            if all(x == 0 for x in Vg):
                continue
            f = functional(sd, Vg)
            fp, fn = tuple(prim(list(f))), tuple(prim([-x for x in f]))
            ws.add(min(fp, fn))
    return ws


# ---------- seccion 2D del cono amplio ----------
def cone_section(sd):
    """Devuelve (ineqs, vertices) de la seccion sum(coords)=1.
    ineqs: lista (alpha,beta,gamma) con alpha + beta*u + gamma*v > 0."""
    D, e, k = sd['D'], sd['e'], sd['k']
    facets = [functional(sd, D[i]) for i in range(e)]
    ineqs = []
    for f in facets:
        ineqs.append((f[0], f[1] - f[0], f[2] - f[0]))
    verts = []
    for i, j in combinations(range(len(ineqs)), 2):
        ai, bi, gi = ineqs[i]
        aj, bj, gj = ineqs[j]
        det = bi * gj - bj * gi
        if det == 0:
            continue
        u = (ai * gj - aj * gi) / (-det)
        v = (ai * bj - aj * bi) / det
        if all(al + bl * u + gl * v >= -1e-9 for (al, bl, gl) in ineqs):
            if not any(abs(u - p[0]) < 1e-7 and abs(v - p[1]) < 1e-7 for p in verts):
                verts.append((u, v))
    if verts:
        cu = sum(p[0] for p in verts) / len(verts)
        cv = sum(p[1] for p in verts) / len(verts)
        verts.sort(key=lambda p: atan2(p[1] - cv, p[0] - cu))
    return ineqs, verts, facets


def wall_in_section(sd, f):
    """Pared f.H=0 en coords (u,v) de la seccion."""
    return (f[0], f[1] - f[0], f[2] - f[0])


def wall_label(f):
    """Escribe la pared como inecuacion en a,b,c (H = a*D3 + b*D4 + c*D5)."""
    t = []
    for var, cc in zip('abc', f):
        if cc == 0:
            continue
        t.append(f"{cc}{var}" if abs(cc) != 1 else (var if cc > 0 else f"-{var}"))
    return (' + '.join(t).replace('+ -', '- ') or '0') + ' = 0'


# sign_vec se importa de toric_cert (misma definicion, sin duplicar)


# ---------- main ----------
def main():
    cases = make_cases()
    print(f"{len(cases)} casos dim 2 con Pic rank 3")
    n_plot = min(len(cases), 100)
    print(f"graficando los primeros {n_plot} en grilla 10x10")
    print()

    ncols = 10
    nrows = int(math.ceil(n_plot / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 4 * nrows))
    axes = np.atleast_2d(axes)

    results = []
    for idx in range(n_plot):
        cs = cases[idx]
        ax = axes[idx // ncols][idx % ncols]
        sd, c1, c2 = cs['sd'], cs['c1'], cs['c2']
        iv, D, e = sd['iv'], sd['D'], sd['e']

        ineqs, verts, facets = cone_section(sd)
        if not verts:
            ax.text(.5, .5, 'sin cono', ha='center', transform=ax.transAxes)
            ax.set_xticks([]); ax.set_yticks([])
            continue

        # paredes numericas EXHAUSTIVAS (numerical_walls_v2), no el viejo
        # "donde se desestabiliza un fibrado"; ya vienen filtradas por (W3).
        from chambers_general import numerical_walls
        rel = [tuple(f) for f in numerical_walls(sd, c1, c2)]

        all_w = [functional(sd, D[i]) for i in range(e)] + rel

        # regiones: muestreo de H amplios.
        # ANTES estaba MAL: se descartaba H con c1.H par ANTES de formar las
        # regiones, asi que una camara cuyo representante muestreado tenia
        # c1.H par DESAPARECIA del conteo. Ahora se forman las camaras
        # (abiertas: signo != 0 en toda pared relevante) y despues se mueve H
        # dentro de la camara hasta que c1.H sea impar.
        regions = {}
        for H in iterproduct(range(1, 14), repeat=3):
            H = list(H)
            if not all(iv(H, D[i]) > 0 for i in range(e)):
                continue
            sv = sign_vec(H, all_w)
            if 0 in sv[e:]:          # sobre una pared: no es camara
                continue
            if sv not in regions or sum(H) < sum(regions[sv]):
                regions[sv] = H
        # mover cada representante a c1.H impar sin salir de su camara
        fixed = {}
        for sv, H in regions.items():
            H2 = find_H_odd(H, all_w, c1, iv)
            if H2 is not None:
                fixed[sv] = H2
        n_skip = len(regions) - len(fixed)
        regions = fixed

        # dibujar cono
        poly = Polygon(verts, closed=True, facecolor='#fffbe6',
                       edgecolor='black', linewidth=1.4)
        ax.add_patch(poly)

        # paredes: un color fijo por hiperplano, con la inecuacion en la leyenda
        us = [p[0] for p in verts]; vs = [p[1] for p in verts]
        ur = np.linspace(min(us) - .05, max(us) + .05, 200)
        for wi, f in enumerate(sorted(rel)):
            col = plt.cm.tab10(wi % 10)
            al, bl, gl = wall_in_section(sd, f)
            lab = wall_label(f)
            if abs(gl) > 1e-12:
                ax.plot(ur, -(al + bl * ur) / gl, color=col, lw=1.6, label=lab)
            elif abs(bl) > 1e-12:
                ax.axvline(-al / bl, color=col, lw=1.6, label=lab)
        if rel:
            ax.legend(fontsize=5, loc='upper right', framealpha=.85,
                      handlelength=1.2, borderpad=.3, labelspacing=.2)

        # calcular y etiquetar cada region
        labels = []
        for sv, H in sorted(regions.items(), key=lambda kv: sum(kv[1])):
            res = run_case(sd['rays'], H, c1, c2, MD_MIN, MD_MAX)
            if res is None:
                continue
            s = sum(H)
            ax.plot(H[1] / s, H[2] / s, 'o', ms=5, color='black', zorder=5)
            ax.annotate(res['ident'], xy=(H[1] / s, H[2] / s), fontsize=7,
                        xytext=(3, 3), textcoords='offset points')
            labels.append(res['ident'])
            results.append({'case': cs['name'], 'c1': c1, 'c2': c2, 'H': H,
                            'c1H': iv(c1, H),
                            'moduli': res['ident'], 'P_t': res['P_t'],
                            'n_loci': res['n_loci'], 'b2': res['b2'],
                            'maxd': res['maxd'], 'conv': res['converged'],
                            'cert_ok': res['cert']['ok'],
                            'cert_reason': res['cert'].get('reason', '')})
            # escritura incremental atomica
            tmp = os.path.join(OUTDIR, 'grid_chambers.json.tmp')
            with open(tmp, 'w') as fh:
                json.dump(results, fh, indent=1)
            os.replace(tmp, os.path.join(OUTDIR, 'grid_chambers.json'))

        ax.set_title(f"{cs['name']}  c1={c1} c2={c2}\n"
                     f"si={sd['si']}  {len(rel)}p {len(regions)}c",
                     fontsize=7)
        ax.set_aspect('equal', adjustable='box')
        ax.set_xlim(min(us) - .06, max(us) + .06)
        ax.set_ylim(min(vs) - .06, max(vs) + .06)
        ax.tick_params(labelsize=5)
        ax.grid(alpha=.25)
        print(f"  [{idx+1}/{n_plot}] {cs['name']} c1={c1} c2={c2}: "
              f"{len(rel)} paredes numericas, {len(regions)} camaras"
              + (f" ({n_skip} con c1 2-divisible)" if n_skip else "")
              + f" -> {sorted(set(labels))}")

    for j in range(n_plot, nrows * ncols):
        axes[j // ncols][j % ncols].axis('off')

    fig.suptitle('Conos amplios y camaras GIT — moduli de dim 2\n'
                 'etiqueta = superficie torica del moduli (certificado det=±1)',
                 fontsize=14)
    out = os.path.join(OUTDIR, 'grid_chambers.png')
    fig.savefig(out, dpi=110, bbox_inches='tight')
    print()
    print(f"guardado en {out}")

    with open(os.path.join(OUTDIR, 'grid_chambers.json'), 'w') as f:
        json.dump(results, f, indent=2)
    from collections import Counter
    print()
    print("moduli por region:")
    for kk, v in Counter(r['moduli'] for r in results).most_common():
        print(f"   {kk:<20} {v}")


if __name__ == "__main__":
    main()
