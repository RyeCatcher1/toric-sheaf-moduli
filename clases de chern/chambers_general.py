"""
chambers_general.py — Cámaras GIT del espacio de moduli para cualquier
superficie tórica lisa.

Uso:
    python chambers_general.py --rays "1,0;0,1;-1,0;0,-1" --c1 "1,1" --c2 2
    python chambers_general.py --rays "1,0;0,1;-1,0;-1,-1;0,-1" --c1 "0,0,-1" --c2 1 --max_delta 4

Soporta Pic rank 2 (plot 1D, ratio) y rank 3 (plot 2D, sección).
Guarda resultados detallados (bundles, pesos, Betti) en JSON.
"""

import sys, os, io, json, argparse
from math import gcd, atan2, comb
from fractions import Fraction
from itertools import product as iterproduct, combinations
import random

# stdout puede ser una pipe cp1252 (p.ej. subprocess capture en Windows) y este
# script imprime chi, Delta, <=, flechas...  Forzar UTF-8 con reemplazo.
for _s in (sys.stdout, sys.stderr):
    try:
        _s.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
    except Exception:
        pass
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                'calculo_numeros_de_betti'))

from toric_cert import (surface_data, run_case, prim, sign_vec, find_H_odd,
                         fmt_pt, is_pal, weights_of)
from numerical_walls_v2 import surface_from_QD, numerical_wall_functionals


def numerical_walls(sd, c1, c2, r=2):
    """EXHAUSTIVE numerical walls of type (r, c1, c2) as dual functionals f
    (wall = {H : sum_j f_j H_j = 0}), keyed exactly like compute_walls().

    Drop-in replacement for  compute_walls + relevant_walls_rank2/3 : the
    numerical-wall definition (Qin / Ellingsrud-Gottsche, Hodge-index bound)
    already includes condition (W3) "xi^perp meets the ample cone", so every
    class returned here is relevant.  See numerical_walls_v2.py.  The old,
    non-exhaustive "walls witnessed by a destabilising bundle" path is still
    available as compute_walls().
    """
    surf = surface_from_QD(sd['rays'], sd['M'], sd['D'])
    return [tuple(f) for f in numerical_wall_functionals(surf, r, c1, c2)]


# =========================================================================
#  Enumerar candidatos (A, Delta, patrón) con c1, c2 fijos
# =========================================================================

def enum_candidates(sd, c1, c2, maxd):
    """Enumera TODOS los candidatos con c1, c2 exactos (sin filtrar estabilidad)."""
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
        # Check c1
        ch1 = [0]*k
        for i in range(e):
            w = 2*A[i] + deltas[i]
            for j in range(k):
                ch1[j] -= w * D[i][j]
        if ch1 != list(c1):
            continue

        for pat in gen_pats([i for i in range(e) if deltas[i] > 0]):
            # c2 via pi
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


# =========================================================================
#  Extraer paredes GIT
# =========================================================================

def compute_walls(sd, cands):
    """Extrae hiperplanos GIT {H: H·V_g = 0} de los candidatos."""
    D, e, k = sd['D'], sd['e'], sd['k']
    M = sd['M']
    walls = {}
    for cd in cands:
        deltas, pat = cd['deltas'], cd['pat']
        tot = [sum(deltas[i]*D[i][j] for i in range(e)) for j in range(k)]
        for g in pat:
            Vg = [tot[j] - 2*sum(deltas[i]*D[i][j] for i in g) for j in range(k)]
            if all(x == 0 for x in Vg):
                continue
            # functional: f tal que H·V = Σ f_j H_j
            f = tuple(sum(M[j][l]*Vg[l] for l in range(k)) for j in range(k))
            fp = tuple(prim(list(f)))
            fn = tuple(prim([-x for x in f]))
            key = min(fp, fn)
            walls.setdefault(key, []).append((cd, g))
    return walls


def relevant_walls_rank2(walls):
    """Para Pic rank 2: pared f[0]*α + f[1]*β = 0 cruza α>0,β>0 iff signos opuestos."""
    return [w for w in walls if w[0]*w[1] < 0]


def relevant_walls_rank3(walls, vertices):
    """Para Pic rank 3: pared cruza la sección 2D del cono amplio."""
    rel = []
    for f in walls:
        # En sección sum=1: H=(1-u-v, u, v), pared: f0(1-u-v)+f1*u+f2*v = 0
        al = f[0]
        bl = f[1] - f[0]
        gl = f[2] - f[0]
        vals = [al + bl*p[0] + gl*p[1] for p in vertices]
        if vals and min(vals) < -1e-9 and max(vals) > 1e-9:
            rel.append(f)
    return rel


# =========================================================================
#  Sección 2D del cono amplio (rank 3)
# =========================================================================

def cone_section_rank3(sd):
    D, e, k = sd['D'], sd['e'], sd['k']
    M = sd['M']
    facets = [tuple(sum(M[j][l]*D[i][l] for l in range(k)) for j in range(k))
              for i in range(e)]
    # En sección sum(coords)=1: H=(1-u-v, u, v)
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
        if all(al + bl*u + gl*v >= -1e-9 for (al,bl,gl) in ineqs):
            if not any(abs(u-p[0])<1e-7 and abs(v-p[1])<1e-7 for p in verts):
                verts.append((u, v))
    if verts:
        cu = sum(p[0] for p in verts)/len(verts)
        cv = sum(p[1] for p in verts)/len(verts)
        verts.sort(key=lambda p: atan2(p[1]-cv, p[0]-cu))
    return ineqs, verts, facets


# =========================================================================
#  Muestrear cámaras
# =========================================================================

def sample_chambers(sd, c1, relevant, facets_func):
    """Muestrea polarizaciones amplias y agrupa por vector de signos."""
    D, iv, e, k = sd['D'], sd['iv'], sd['e'], sd['k']
    all_walls = facets_func + list(relevant)

    regions = {}
    # Systematic search
    lim = 14 if k == 3 else 20
    for co in iterproduct(range(1, lim), repeat=k):
        H = list(co)
        if not all(iv(H, D[i]) > 0 for i in range(e)):
            continue
        sv = sign_vec(H, all_walls)
        if 0 in sv[e:]:  # on a wall
            continue
        if sv not in regions or sum(H) < sum(regions[sv]):
            regions[sv] = H

    # Move each to c1·H odd
    fixed = {}
    for sv, H in regions.items():
        H2 = find_H_odd(H, all_walls, c1, iv)
        if H2 is not None:
            fixed[sv] = H2
    return fixed


# =========================================================================
#  Plot
# =========================================================================

def plot_rank2(relevant, chambers_data, c1, c2, rays, outfile):
    """Plot 1D: el cono amplio es un intervalo de ratios, paredes son puntos."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ratios = sorted(Fraction(-w[1], w[0]) for w in relevant if w[0] != 0)

    fig, ax = plt.subplots(1, 1, figsize=(12, 3))
    # Dibujar eje
    if ratios:
        rmin = float(min(ratios)) * 0.5
        rmax = float(max(ratios)) * 1.5
    else:
        rmin, rmax = 0.1, 5.0
    ax.axhline(0, color='black', lw=1)
    ax.set_xlim(rmin, rmax)
    ax.set_ylim(-1, 1.5)

    # Paredes
    for r in ratios:
        ax.axvline(float(r), color='red', lw=2, ls='--', alpha=0.7)
        ax.text(float(r), -0.5, f"β/α={r}", ha='center', fontsize=8, color='red')

    # Cámaras
    for cd in chambers_data:
        H = cd['H']
        ratio_val = H[1] / H[0] if H[0] != 0 else 999
        label = cd['P_t'] if cd['P_t'] != 'vacio' else '∅'
        ax.plot(ratio_val, 0, 'o', ms=10, color='blue')
        ax.text(ratio_val, 0.3, label, ha='center', fontsize=7, rotation=30)

    ax.set_xlabel("β/α")
    ax.set_title(f"Cámaras: F₀, c₁=({','.join(map(str,c1))}), c₂={c2}")
    ax.set_yticks([])
    fig.savefig(outfile, dpi=120, bbox_inches='tight')
    print(f"  Plot guardado en {outfile}")


def plot_rank3(sd, relevant, vertices, chambers_data, c1, c2, outfile):
    """Plot 2D: sección del cono amplio con paredes y etiquetas."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    import numpy as np

    fig, ax = plt.subplots(1, 1, figsize=(8, 8))

    # Cono amplio
    if vertices:
        poly = Polygon(vertices, closed=True, facecolor='#fffbe6',
                       edgecolor='black', linewidth=1.5)
        ax.add_patch(poly)

    us = [p[0] for p in vertices]
    vs_pts = [p[1] for p in vertices]

    # Paredes
    ur = np.linspace(min(us)-0.05, max(us)+0.05, 300)
    colors = plt.cm.tab10(np.linspace(0, 1, max(len(relevant), 1)))
    for wi, f in enumerate(sorted(relevant)):
        col = colors[wi % len(colors)]
        al = f[0]; bl = f[1]-f[0]; gl = f[2]-f[0]
        if abs(gl) > 1e-12:
            v_line = -(al + bl*ur)/gl
            ax.plot(ur, v_line, color=col, lw=1.5, label=f"V={list(f)}")
        elif abs(bl) > 1e-12:
            ax.axvline(-al/bl, color=col, lw=1.5, label=f"V={list(f)}")

    # Cámaras
    for cd in chambers_data:
        H = cd['H']
        s = sum(H)
        u_pt, v_pt = H[1]/s, H[2]/s
        label = cd['P_t'] if cd['P_t'] != 'vacio' else '∅'
        ax.plot(u_pt, v_pt, 'o', ms=7, color='black', zorder=5)
        ax.annotate(label, xy=(u_pt, v_pt), fontsize=6,
                    xytext=(4, 4), textcoords='offset points',
                    bbox=dict(boxstyle='round,pad=0.2', fc='white', alpha=0.8))

    if relevant:
        ax.legend(fontsize=7, loc='upper right')
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlim(min(us)-0.05, max(us)+0.05)
    ax.set_ylim(min(vs_pts)-0.05, max(vs_pts)+0.05)
    ax.set_xlabel("u (coord D₄)")
    ax.set_ylabel("v (coord D₅)")
    ax.set_title(f"Cámaras: c₁={c1}, c₂={c2}, dim={4*c2-sd['iv'](c1,c1)-3}")
    ax.grid(alpha=0.3)
    fig.savefig(outfile, dpi=120, bbox_inches='tight')
    print(f"  Plot guardado en {outfile}")


# =========================================================================
#  Main
# =========================================================================

def _print_fingerprints(rays, H, c1, c2, res, args):
    """La FINGERPRINT equivariante de cada componente conexa.

    fp(E) = ( chi_T(X, E (x) L) )_L  con  L en  {O, O(D_0), ..., O(D_{e-1}),
    O(D_rho1 + D_rho2) }: e + 2 polinomios de Laurent en Z[M], calculados por
    localizacion igual que Ext^1 (representacion del haz en cada punto fijo,
    dividida por prod (1 - t^{-u_i}) con u_i la base dual del cono).

    Se evalua en el estrato GENERICO de cada componente: la clase en K_T es
    localmente constante, asi que los estratos de borde dan lo mismo y no se
    repiten."""
    import fingerprints as fp
    from loci_cache import get_loci
    extra = tuple(int(x) for x in args.fp_extra.split(","))
    fam = fp.twist_family(len(rays), extra)
    d = get_loci(rays, H, c1, c2, res.get("maxd") or args.max_delta,
                 verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    print(f"    fingerprints ({len(fam)} twists: "
          f"{', '.join(nm for nm, _ in fam)})")
    for i, (en, r) in enumerate(zip(loci, res["roles"] if "roles" in res
                                    else res["loci"])):
        role = r["role"] if isinstance(r, dict) else None
        if role == "borde":
            continue            # misma clase en K_T que su generico
        lab = (r.get("comp") or f"p{i+1}") if isinstance(r, dict) else f"#{i+1}"
        print(f"      {lab}:")
        for nm, P in fp.fingerprint(rays, en, fam):
            print(f"         {nm:16s} rk={sum(P.values()):<4} "
                  f"mu={fp.first_moment_vec(P)}   {fp.fmt_poly(P)}")


def main():
    parser = argparse.ArgumentParser(description="Cámaras GIT del moduli")
    parser.add_argument("--rays", required=True,
                        help="Rayos formato (1,0),(0,1),... o 1,0;0,1;...  --  separados por ';', e.g. '1,0;0,1;-1,0;0,-1'")
    parser.add_argument("--c1", required=True,
                        help="c1 en base Pic, e.g. '1,1' o '0,0,-1'")
    parser.add_argument("--c2", type=int, required=True)
    from effective_bound import add_mode_args, resolve_mode, stop_line
    add_mode_args(parser)
    parser.add_argument("--md_min", type=int, default=None,
                        help="converge: valor inicial (igual que --max-delta)")
    parser.add_argument("--outdir", default="plots")
    parser.add_argument("--name", default=None, help="Nombre para archivos de salida")
    parser.add_argument("--fingerprints", action="store_true",
                        help="imprimir la FINGERPRINT equivariante de cada "
                             "componente conexa: la tupla de chi_T(X, E (x) L) "
                             "para L en {O, O(D_rho), O(D_0+D_1)} (e+2 twists), "
                             "calculada por localizacion.  Ver fingerprints.py")
    parser.add_argument("--fp-extra", default="0,1",
                        help="el par rho1,rho2 del twist extra O(D_i+D_j)")
    parser.add_argument("--walls", choices=["v1", "v2"], default="v2",
                        help="v2 = enumeracion EXHAUSTIVA de paredes numericas "
                             "(numerical_walls_v2). v1 = paredes atestiguadas por "
                             "un fibrado que se desestabiliza (no exhaustivo).")
    parser.add_argument("--open", dest="open_img", action="store_true",
                        help="al terminar, generar el plot detallado y abrir "
                             "las imagenes en el visor del sistema")
    # permitir valores con signo negativo en --c1 / --rays (argparse los toma
    # como flags): reescribir "--c1 -3,-2" -> "--c1=-3,-2"
    _argv, _fixed, _i = sys.argv[1:], [], 0
    while _i < len(_argv):
        if _argv[_i] in ("--c1", "--rays", "--name") and _i + 1 < len(_argv):
            _fixed.append(f"{_argv[_i]}={_argv[_i+1]}"); _i += 2
        else:
            _fixed.append(_argv[_i]); _i += 1
    args = parser.parse_args(_fixed)
    if args.max_delta is None:
        args.max_delta = args.md_min
    mode, args.max_delta = resolve_mode(args, legacy="converge")

    from presets import parse_rays
    rays = parse_rays(args.rays)      # acepta "(1,0),(0,1)" y "1,0;0,1"
    c1 = list(map(int, args.c1.split(',')))
    c2 = args.c2

    sd = surface_data(rays)
    e, k = sd['e'], sd['k']
    iv, D = sd['iv'], sd['D']

    os.makedirs(args.outdir, exist_ok=True)
    name = args.name or f"chambers_k{k}_c2{c2}"

    c1sq = iv(c1, c1)
    dim_M = 4*c2 - c1sq - 3

    print("="*70)
    print(f"  Rayos: {rays}")
    print(f"  Pic rank: {k}, #rayos: {e}")
    print(f"  D_i^2 = {sd['si']}")
    print(f"  c1 = {c1}, c1² = {c1sq}, c2 = {c2}")
    print(f"  dim M = {dim_M}")
    print("="*70)
    print()

    M = sd['M']
    facets_func = [tuple(sum(M[j][l]*D[i][l] for l in range(k)) for j in range(k))
                   for i in range(e)]
    vertices = None
    if k == 3:
        ineqs, vertices, facets_raw = cone_section_rank3(sd)

    # 1-2-3. Paredes
    if args.walls == "v2":
        print("1-2) Paredes numericas EXHAUSTIVAS (numerical_walls_v2)...")
        cands = []                       # no hace falta enumerar para hallar paredes
        walls = {}
        relevant = numerical_walls(sd, c1, c2)
    else:
        print("1) Enumerando candidatos...")
        cands = enum_candidates(sd, c1, c2, args.max_delta)
        print(f"   {len(cands)} candidatos con Δ ≤ {args.max_delta}")
        print("2) Paredes GIT atestiguadas (no exhaustivo)...")
        walls = compute_walls(sd, cands)
        print(f"   {len(walls)} hiperplanos distintos")
        if k == 2:
            relevant = relevant_walls_rank2(walls)
        elif k == 3:
            relevant = relevant_walls_rank3(walls, vertices)
        else:
            relevant = list(walls.keys())

    print(f"   Relevantes: {len(relevant)}")
    for w in relevant:
        print(f"     {list(w)}")
    print()

    # 4. Muestrear cámaras
    print("3) Cámaras...")
    if args.walls == "v2":                 # exactas: ninguna camara se escapa
        from exact_chambers import chambers_by_sign
        relevant, chambers = chambers_by_sign(rays, c1, c2)
    else:
        chambers = sample_chambers(sd, c1, relevant, facets_func)
    print(f"   {len(chambers)} cámaras detectadas")
    print()

    # 5. Calcular Betti por cámara
    print("4) Calculando Betti por cámara...")
    print("="*70)
    chambers_data = []
    for sig, H in sorted(chambers.items(), key=lambda kv: sum(kv[1])):
        res = run_case(rays, H, c1, c2, args.max_delta, args.md_max, mode)
        if res is None:
            continue
        entry = {
            'sig': list(sig),
            'H': H,
            'H_dot_Di': [iv(H, D[i]) for i in range(e)],
            'c1_dot_H': iv(c1, H),
            'P_t': res['P_t'],
            'betti': res['betti'],
            'chi': res['chi'],
            'pal': res['pal'],
            'converged': res['converged'],
            'stop': res['stop'],
            'n_loci': res['n_loci'],
            'bundles': res['loci'],
            # estructura de COMPONENTES conexas (no de estratos)
            'n_isolated': res.get('n_isolated'),
            'n_components': res.get('n_components'),
            'n_boundary': res.get('n_boundary'),
            'components': res.get('components'),
            'bb_betti': res.get('bb_betti'),
        }
        chambers_data.append(entry)
        print(f"  Cámara sig={sig[:e]}|{sig[e:]}")
        print(f"    H={H}, H·D_i={entry['H_dot_Di']}, c1·H={entry['c1_dot_H']}")
        print(f"    P_t = {res['P_t']}, χ={res['chi']}, pal={res['pal']}, "
              f"conv={res['converged']}")
        print(f"    {stop_line(res['stop'])}")
        # La enumeracion da ESTRATOS, no componentes conexas del locus fijo.
        # El generico de una componente se detecta por la igualdad
        #     max(b-3, 0) + n_free == n_0   ( = dim F_alpha )
        # y los demas son estratos de BORDE: patrones mas gruesos, limites en
        # los que dos rectas colisionan, que viven en la CLAUSURA del generico
        # -- la misma componente, ya contada.  Ver toric_cert.component_structure.
        n_iso = res.get('n_isolated')
        if n_iso is None:                      # por si run_case es una version vieja
            print(f"    {res['n_loci']} estratos:")
        else:
            desc = f"{n_iso} punto(s) fijo(s) aislado(s)"
            if res['n_components']:
                desc += f" + {res['n_components']} componente(s) de dim > 0"
            print(f"    locus fijo: {desc}")
            if res['n_boundary']:
                print(f"      ({res['n_boundary']} estrato(s) de borde "
                      f"descartado(s): clausura de su generico)")
            for cmp_ in res['components']:
                lab = cmp_.get('label', '?')
                mem = ([cmp_.get('generic_stratum')]
                       + list(cmp_.get('boundary_strata') or []))
                gen = cmp_.get('generic_stratum')
                bnd = cmp_.get('boundary_strata') or []
                print(f"      {lab}: dim={cmp_['dim']} n+={cmp_['n_plus']} "
                      f"b={cmp_['b']} n_free={cmp_.get('n_free', 0)} "
                      f"w={cmp_['w']}  [{cmp_['how']}]")
                frag = f"#{gen+1} (genérico)" if gen is not None else "?"
                if bnd:
                    frag += "  +  " + ", ".join(f"#{j+1}" for j in bnd) + " (borde)"
                print(f"         estratos de {lab}: {frag}")
            if res.get('n_ambiguous'):
                print(f"      {res['n_ambiguous']} estrato(s) de borde que "
                      f"localmente podrian ser de VARIAS componentes:")
                for am in (res.get('ambiguous') or [])[:6]:
                    print(f"         #{am['stratum']+1} -> "
                          f"{' o '.join(am['candidates'])}")
                if res['n_ambiguous'] > 6:
                    print(f"         ... y {res['n_ambiguous']-6} mas")
                print(f"         (la asignacion global es un emparejamiento "
                      f"bipartito: test T5 de verify_bb.py)")
            if res.get('n_orphans'):
                print(f"      AVISO: {res['n_orphans']} estrato(s) de borde sin "
                      f"componente asignada")
            if res.get('bb_betti') is not None and res['bb_betti'] != res['betti']:
                print(f"      AVISO: el reensamblaje BB da {res['bb_betti']}, "
                      f"distinto de {res['betti']}")
            print(f"    {res['n_loci']} estratos enumerados:")
        for bi_, b in enumerate(res['loci'], 1):
            comp = b.get('comp')
            if b.get('role') == 'punto':
                tag = 'punto    '
            elif b.get('role') == 'generico':
                tag = f"{comp} genér"
            elif b.get('role') == 'borde':
                tag = f"{comp} borde" if comp else "borde  ??"
            else:
                tag = '         ' 
            rule = ""
            if b.get('role') in ('generico', 'borde'):
                rule = (f"   (b-3)+n_free = {max(b['b']-3,0)}+{b['n_free']}"
                        f" = {b['rule_lhs']}"
                        f" {'=' if b['rule_lhs'] == b['n_zero'] else '!='}"
                        f" n0={b['n_zero']}")
            print(f"      #{bi_:<2} [{tag:>9}] A={b['A']} Δ={b['deltas']} "
                  f"pat={b['pattern']}{rule}")
            print(f"                 pesos={b['pesos']} n+={b['n_i']} "
                  f"n0={b['n_zero']}")
        if args.fingerprints:
            try:
                _print_fingerprints(rays, H, c1, c2, res, args)
            except Exception as ex:                   # noqa: BLE001
                print(f"      (fingerprints fallaron: {type(ex).__name__}: {ex})")
        print()

    # 6. Guardar JSON
    outjson = os.path.join(args.outdir, f"{name}.json")
    with open(outjson, 'w') as f:
        json.dump({
            'rays': [list(r) for r in rays],
            'c1': c1, 'c2': c2, 'c1_sq': c1sq, 'dim_M': dim_M,
            'pic_rank': k, 'si': sd['si'],
            'int_matrix': [list(row) for row in sd['M']],
            'n_candidates': len(cands),
            'n_walls_total': len(walls),
            'relevant_walls': [list(w) for w in relevant],
            'chambers': chambers_data,
        }, f, indent=2)
    print(f"  JSON guardado en {outjson}")

    # 7. Plot
    outpng = os.path.join(args.outdir, f"{name}.png")
    if k == 2:
        plot_rank2(relevant, chambers_data, c1, c2, rays, outpng)
    elif k == 3:
        if vertices:
            plot_rank3(sd, relevant, vertices, chambers_data, c1, c2, outpng)
        else:
            print("  (sin vértices para plotear)")
    elif k == 4:
        # La seccion afin del cono amplio es un politopo acotado para cualquier
        # rho (Nef es poliedrico y fuertemente convexo); para rho = 4 es un
        # solido de dimension 3 y las camaras se dibujan dentro.  No hace falta
        # que el cono nef sea simplicial.
        try:
            import plot_chambers_slice as pcs
            geo4 = pcs.collect(rays, c1, c2)
            adj4 = pcs.adjacency(geo4)
            tess4 = pcs.tessellation_check(geo4)
            pcs.make_figure(outpng, rays, c1, c2, geo4, adj4, tess4)
            if tess4 is not None:
                print(f"  (rho 4: seccion solida; las camaras "
                      f"{'TESELAN' if tess4[0] else 'NO teselan'} la seccion, "
                      f"error relativo {tess4[1]:.1e})")
        except Exception as ex:                          # noqa: BLE001
            print(f"  (plot rho 4 fallo: {ex})")
    else:
        print(f"  (Pic rank {k}: la seccion es de dimension {k-1}, sin dibujo; "
              f"el detalle de fibrados si se genera)")

    # 8. Resumen
    print()
    print("="*70)
    print("RESUMEN")
    print("="*70)
    print(f"  Paredes relevantes: {len(relevant)}")
    print(f"  Cámaras: {len(chambers_data)}")
    for cd in chambers_data:
        # OJO: n_loci cuenta ESTRATOS, no puntos fijos.  Varios estratos caen
        # en la misma componente conexa del locus fijo (los de borde estan en
        # la clausura del generico), asi que llamarlos "puntos fijos"
        # sobrecuenta.  Ver toric_cert.component_structure.
        if cd.get("n_isolated") is None:
            extra = f"({cd['n_loci']} estratos)"
        else:
            extra = f"({cd['n_isolated']} puntos aislados"
            if cd.get("n_components"):
                extra += f" + {cd['n_components']} comp. dim>0"
            if cd.get("n_boundary"):
                extra += f", {cd['n_boundary']} de borde"
            extra += f"; {cd['n_loci']} estratos)"
        print(f"    P_t = {cd['P_t']:<30} χ={cd['chi']}  {extra}")

    # 9. Abrir imagenes
    if args.open_img:
        import subprocess as _sp
        detail_png = os.path.join(args.outdir, f"{name}_detail.png")
        try:
            _sp.run([sys.executable, "plot_chambers_detail.py", outjson],
                    cwd=os.path.dirname(os.path.abspath(__file__)), timeout=60)
        except Exception as ex:
            print(f"  (plot detallado falló: {ex})")
        for img in (outpng, detail_png):
            if os.path.exists(img):
                print(f"  abriendo {img}")
                try:
                    if sys.platform == "win32":
                        os.startfile(os.path.abspath(img))            # noqa
                    elif sys.platform == "darwin":
                        _sp.Popen(["open", img])
                    else:
                        _sp.Popen(["xdg-open", img])
                except Exception as ex:
                    print(f"  (no se pudo abrir {img}: {ex})")


if __name__ == "__main__":
    main()
