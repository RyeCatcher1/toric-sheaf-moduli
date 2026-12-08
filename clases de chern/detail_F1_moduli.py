"""
detail_F1_moduli.py — Detalle completo de los casos dim=2, b_2=2 sobre dP7
donde el modulo reconstruido es F_1, contrastado con el caso F_0.

Casos:
  (a) dP7, c1 = [0,0,-1] = -D5,      c2 = 1, H = [2,3,2] = -K   -> F_1
  (b) dP7, c1 = [0,-2,-1] = -2D4-D5, c2 = 1, H = [2,3,2]        -> F_1
  (c) dP7, c1 = [0,-1,0]  = -D4,     c2 = 1, H = [2,3,2]        -> F_0

Para cada uno:
  - invariantes de la superficie base y del modulo
  - los 4 puntos fijos con filtraciones de Klyachko, patron de rectas, Ext^1
  - reconstruccion del abanico paso a paso, VERIFICANDO la base dual
  - autointersecciones y identificacion
  - contraste con la regla EQUIVOCADA (rayos = pesos) para ver que falla
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys, os, io
from math import atan2

sys.stdout.reconfigure(line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'calculo_numeros_de_betti'))

import numpy as np
from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
H = [2, 3, 2]
C2 = 1
MAXD = 3

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)
LBL = {i: f"D{i+1}" for i in range(e)}


def iv(d1, d2):
    return sum(d1[a] * d2[b] * int_matrix[a][b] for a in range(k) for b in range(k))


def weights_of(ext1):
    ws = []
    for w, c in sorted((ext1 or {}).items()):
        if c > 0:
            ws.extend([tuple(w)] * c)
    return ws


def dual_rays(w1, w2, verbose=False):
    """Los pesos tangentes son los generadores de sigma^dual = base dual de los
    rayos. Luego rayos = COLUMNAS de W^{-1}, con W = filas(w1, w2)."""
    a, b = w1
    c, d = w2
    det = a * d - b * c
    if det == 0:
        return None, det
    if det not in (1, -1):
        return None, det
    # W^{-1} = (1/det) [[d, -b], [-c, a]]  -> columnas
    n1 = (d // det, (-c) // det)
    n2 = ((-b) // det, a // det)
    if verbose:
        print(f"        W = [[{a},{b}],[{c},{d}]],  det = {det}")
        print(f"        W^-1 = (1/{det})[[{d},{-b}],[{-c},{a}]]"
              f"  ->  columnas n1={n1}, n2={n2}")
        # verificar <w_i, n_j> = delta_ij
        chk = [
            (w1, n1, w1[0]*n1[0] + w1[1]*n1[1], 1),
            (w1, n2, w1[0]*n2[0] + w1[1]*n2[1], 0),
            (w2, n1, w2[0]*n1[0] + w2[1]*n1[1], 0),
            (w2, n2, w2[0]*n2[0] + w2[1]*n2[1], 1),
        ]
        ok = all(got == want for _, _, got, want in chk)
        parts = [f"<{w},{n}>={got}" for w, n, got, _ in chk]
        print(f"        verificacion base dual: {', '.join(parts)}"
              f"   {'OK' if ok else '*** FALLA ***'}")
    return (n1, n2), det


def self_intersections(rays):
    n = len(rays)
    out = []
    for i in range(n):
        prev, cur, nxt = rays[(i-1) % n], rays[i], rays[(i+1) % n]
        sx, sy = prev[0] + nxt[0], prev[1] + nxt[1]
        if cur[0] != 0:
            a = -sx // cur[0]
        else:
            a = -sy // cur[1]
        out.append(a)
    return out


def identify(rays, si):
    n = len(rays)
    if n == 3:
        return "P^2"
    if n == 4:
        if all(s == 0 for s in si):
            return "F_0 = P^1 x P^1"
        neg = [s for s in si if s < 0]
        if len(neg) == 1:
            return f"F_{-neg[0]}"
        return f"4 rayos, autointersecciones {si}"
    return f"{n} rayos, autointersecciones {si}"


def analyze(c1, label):
    print("=" * 96)
    print(f"CASO {label}:  dP7,  c1 = {c1},  c2 = {C2},  H = {H}")
    print("=" * 96)

    c1sq = iv(c1, c1)
    print(f"  base: dP7, {e} rayos {RAYS}")
    print(f"        matriz de interseccion {{D3,D4,D5}} = {int_matrix}")
    print(f"        H = {H},  H^2 = {iv(H,H)},  H.D_i = {[iv(H, D_in_basis[i]) for i in range(e)]}")
    print(f"        c1 = {c1},  c1^2 = {c1sq},  c1.H = {iv(c1,H)}"
          f" ({'impar' if iv(c1,H) % 2 else 'PAR -> ojo, semiestables estrictos'})")
    print(f"        dim = 4*{C2} - ({c1sq}) - 3 = {4*C2 - c1sq - 3}")
    print()

    old = sys.stdout
    sys.stdout = io.StringIO()
    layers, betti, expdim, total = precompute_all_loci(RAYS, H, c1, C2, max_delta=MAXD)
    sys.stdout = old

    ks = sorted(betti)
    terms = [f"{betti[d]}t^{d}" if d else str(betti[d]) for d in ks]
    print(f"  P_t = {' + '.join(terms)}   b_2 = {betti.get(2,0)}   "
          f"chi = {sum(betti.values())}   #loci = {total}")
    print()

    loci = [en for L in layers for en in L['entries']]

    print("  PUNTOS FIJOS")
    print("  " + "-" * 92)
    for idx, en in enumerate(loci):
        ws = weights_of(en['ext1_weights'])
        pat = en['pattern']
        if isinstance(pat, str):
            # precompute_all_loci guarda el patron como string
            pat_str = pat
            m = pat.count('frozenset') if 'frozenset' in pat else 1
        elif pat in (None, 'single'):
            pat_str, m = str(pat), 1
        else:
            pat_str = " | ".join(sorted(
                "{" + ",".join(LBL[r] for r in sorted(g)) + "}" for g in pat))
            m = len(pat)
        print(f"    Punto {idx+1}:  A = {tuple(en['A'])}   Delta = {tuple(en['deltas'])}")
        print(f"       rectas iguales: {pat_str}   (m = {m} rectas distintas)")
        # filtraciones de Klyachko
        for i in range(e):
            A_i, d_i = en['A'][i], en['deltas'][i]
            if d_i == 0:
                desc = f"C^2 para todo j <= {-A_i}   (rayo inactivo)"
            else:
                desc = (f"C^2 si j <= {-(A_i+d_i)};  recta si "
                        f"{-(A_i+d_i)+1} <= j <= {-A_i};  0 si j > {-A_i}")
            print(f"         {LBL[i]} {RAYS[i]}: A={A_i}, D={d_i}  ->  {desc}")
        print(f"       Ext^1 pesos = {', '.join(str(w) for w in ws)}")
        print(f"       n_i = {en['n_i']}   n+ = {en['n_plus']}   "
              f"n- = {en['n_minus']}   n0 = {en['n_zero']}"
              f"   [{'punto aislado' if en['n_zero']==0 else '(P^1)^'+str(en['n_zero'])}]")
        print(f"       aporta t^{2*en['n_i']}")
        print()

    # ---------- reconstruccion ----------
    print("  RECONSTRUCCION DEL ABANICO DEL MODULO")
    print("  (pesos tangentes = generadores de sigma^dual  =>  rayos = columnas de W^-1)")
    print("  " + "-" * 92)
    cones = []
    bad = None
    for idx, en in enumerate(loci):
        ws = weights_of(en['ext1_weights'])
        print(f"    Punto {idx+1}: pesos {ws[0]}, {ws[1]}")
        rr, det = dual_rays(ws[0], ws[1], verbose=True)
        if rr is None:
            bad = f"punto {idx+1}: det = {det}, no unimodular"
            print(f"        *** det = {det}, cono no liso ***")
        else:
            cones.append(rr)
            print(f"        => cono generado por {rr[0]}, {rr[1]}")
        print()

    if bad:
        print(f"    No reconstruible: {bad}")
        print()
        return

    rays_m = sorted({r for c in cones for r in c}, key=lambda v: atan2(v[1], v[0]))
    print(f"    rayos del modulo (ordenados por angulo): {rays_m}")
    print(f"    numero de rayos = {len(rays_m)}, numero de puntos fijos = {len(loci)}"
          f"   {'OK' if len(rays_m)==len(loci) else '*** NO CUADRA ***'}")

    # lisura del abanico completo
    n = len(rays_m)
    print("    conos consecutivos (det debe ser +-1):")
    for i in range(n):
        p, q = rays_m[i], rays_m[(i+1) % n]
        d = p[0]*q[1] - p[1]*q[0]
        print(f"       {p},{q}: det = {d}  {'OK' if abs(d)==1 else '*** FALLA ***'}")

    si = self_intersections(rays_m)
    print(f"    autointersecciones (de n_{{i-1}} + n_{{i+1}} = -a_i n_i):")
    for i in range(n):
        prev, cur, nxt = rays_m[(i-1) % n], rays_m[i], rays_m[(i+1) % n]
        print(f"       D_{i}: {prev} + {nxt} = "
              f"({prev[0]+nxt[0]},{prev[1]+nxt[1]}) = {-si[i]} * {cur}"
              f"   =>  D_{i}^2 = {si[i]}")
    print()
    print(f"    ===> EL MODULO ES {identify(rays_m, si)}")
    print()

    # ---------- contraste con la regla equivocada ----------
    wrong = sorted({w for en in loci for w in weights_of(en['ext1_weights'])},
                   key=lambda v: atan2(v[1], v[0]))
    print(f"    (contraste) si se usaran los pesos DIRECTAMENTE como rayos:")
    print(f"       daria {len(wrong)} vectores distintos: {wrong}")
    if len(wrong) != len(loci):
        print(f"       -> {len(wrong)} != {len(loci)} puntos fijos, la regla equivocada FALLA aqui")
    else:
        print(f"       -> coincide en cantidad; en este caso la regla equivocada no se distingue")
    print()


analyze([0, 0, -1], "(a)  c1 = -D5")
analyze([0, -2, -1], "(b)  c1 = -2*D4 - D5")
analyze([0, -1, 0], "(c)  c1 = -D4   [para contrastar: este da F_0]")
