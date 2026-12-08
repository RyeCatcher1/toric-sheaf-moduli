"""
recheck_F1_case.py — Verifica los casos dim=2, b2=2 sobre dP7 que la busqueda
reporto como modulo = F_1, contra el caso que reporto F_0.

dP7: rayos (1,0),(0,1),(-1,0),(-1,-1),(0,-1),  H = [2,3,2] = -K,  c2 = 1
  (a) c1 = [0,0,-1]   -> reportado F_1
  (b) c1 = [0,-2,-1]  -> reportado F_1
  (c) c1 = [0,-1,0]   -> reportado F_0   (control)

Reconstruccion: los pesos tangentes en un punto fijo son los generadores de
sigma^dual, o sea la base dual de los rayos del cono. Por lo tanto
    rayos = COLUMNAS de W^{-1},   W = matriz con los pesos como FILAS.
Se verifica explicitamente <w_i, n_j> = delta_ij en cada punto.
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

from betti_general import build_fan_from_rays
from moduli_viewer_general import precompute_all_loci

RAYS = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
H = [2, 3, 2]
C2 = 1
MAXD = 3

fan, D_in_basis, int_matrix = build_fan_from_rays(RAYS)
e, k = len(RAYS), len(fan.pic_basis)


def iv(d1, d2):
    return sum(d1[a] * d2[b] * int_matrix[a][b] for a in range(k) for b in range(k))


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
        return None, det, None
    n1 = (d // det, (-c) // det)
    n2 = ((-b) // det, a // det)
    chk = [(w1[0]*n1[0] + w1[1]*n1[1], 1),
           (w1[0]*n2[0] + w1[1]*n2[1], 0),
           (w2[0]*n1[0] + w2[1]*n1[1], 0),
           (w2[0]*n2[0] + w2[1]*n2[1], 1)]
    return (n1, n2), det, all(g == w for g, w in chk)


def self_ints(rays):
    n = len(rays)
    out = []
    for i in range(n):
        prev, cur, nxt = rays[(i-1) % n], rays[i], rays[(i+1) % n]
        sx, sy = prev[0] + nxt[0], prev[1] + nxt[1]
        out.append(-sx // cur[0] if cur[0] != 0 else -sy // cur[1])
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
        return f"4 rayos, si = {si}"
    return f"{n} rayos, si = {si}"


def analyze(c1, tag):
    c1sq = iv(c1, c1)
    print("=" * 92)
    print(f"{tag}   dP7,  c1 = {c1},  c2 = {C2},  H = {H}")
    print("=" * 92)
    print(f"  c1^2 = {c1sq},  c1.H = {iv(c1,H)}"
          f" ({'impar' if iv(c1,H) % 2 else 'PAR -> semiestables estrictos posibles'})"
          f",  dim = {4*C2 - c1sq - 3}")

    old = sys.stdout
    sys.stdout = io.StringIO()
    layers, betti, expdim, total = precompute_all_loci(RAYS, H, c1, C2, max_delta=MAXD)
    sys.stdout = old

    ks = sorted(betti)
    print(f"  P_t = {' + '.join(f'{betti[d]}t^{d}' if d else str(betti[d]) for d in ks)}"
          f"   b_2 = {betti.get(2,0)}   chi = {sum(betti.values())}   #loci = {total}")
    print()

    loci = [en for L in layers for en in L['entries']]

    print("  puntos fijos (Kool A, Delta, patron, pesos de Ext^1):")
    for i, en in enumerate(loci):
        ws = weights_of(en['ext1_weights'])
        print(f"    P{i+1}: A={tuple(en['A'])}  D={tuple(en['deltas'])}")
        print(f"        patron = {en['pattern']}")
        print(f"        pesos = {ws}   n_i={en['n_i']}  n0={en['n_zero']}"
              f"  -> aporta t^{2*en['n_i']}")
    print()

    print("  reconstruccion (rayos = columnas de W^-1):")
    cones, ok_all = [], True
    for i, en in enumerate(loci):
        ws = weights_of(en['ext1_weights'])
        if len(ws) != 2:
            print(f"    P{i+1}: {len(ws)} pesos, se esperaban 2 -> abortar")
            ok_all = False
            break
        rr, det, dual_ok = dual_rays(ws[0], ws[1])
        if rr is None:
            print(f"    P{i+1}: pesos {ws}, det = {det} (no unimodular) -> abortar")
            ok_all = False
            break
        cones.append(rr)
        print(f"    P{i+1}: pesos {ws[0]},{ws[1]}  det={det}  -> cono {rr[0]},{rr[1]}"
              f"   base dual {'OK' if dual_ok else '*** FALLA ***'}")
    if not ok_all:
        print()
        return

    rays_m = sorted({r for c in cones for r in c}, key=lambda v: atan2(v[1], v[0]))
    n = len(rays_m)
    print(f"    rayos: {rays_m}   ({n} rayos vs {len(loci)} puntos fijos"
          f" {'OK' if n == len(loci) else '*** NO CUADRA ***'})")
    smooth = all(abs(rays_m[i][0]*rays_m[(i+1) % n][1]
                     - rays_m[i][1]*rays_m[(i+1) % n][0]) == 1 for i in range(n))
    print(f"    abanico completo y liso: {'SI' if smooth else 'NO'}")
    si = self_ints(rays_m)
    print(f"    autointersecciones: {si}")
    print(f"    ===> modulo = {identify(rays_m, si)}")
    print()


analyze([0, 0, -1], "(a)")
analyze([0, -2, -1], "(b)")
analyze([0, -1, 0], "(c) control")
