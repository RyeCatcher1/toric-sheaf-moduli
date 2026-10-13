"""
find_PT_P2.py -- busca (X, c1, c2) con  M_H(2,c1,c2)  isomorfo al threefold de
Fano  P(T_{P^2}) = Fl(1,2;3)  (del Pezzo de grado 6, rho = 2, indice 2).

INVARIANTES OBJETIVO
    dim M = 3
    Betti = (1, 2, 2, 1)   =>  b_2 = 2,  e(M) = 6
    (-K_M)^3 = 48          =>  (-K_M)^3 + 4 e(M) = 48 + 24 = 72
    6 puntos fijos AISLADOS (no componentes de dimension positiva)
    grafo GKM = K_{3,3}    (grafo de Cayley de S_3 con las 3 transposiciones:
                            6 vertices, 9 aristas, bipartito por la paridad)

OJO: V_7 = Bl_pt P^3 comparte rho = 2, indice 2, e = 6 y Betti (1,2,2,1).  Lo
UNICO que los separa es el volumen, 56 contra 48 -- y el grafo GKM, que en V_7
es el PRISMA (2 triangulos) y en P(T_{P^2}) es K_{3,3} (bipartito, 0
triangulos).  Asi que el volumen o el grafo son obligatorios; los Betti no
bastan.

DONDE BUSCAR.  Si alguna camara tiene M = vacio, el invariante de wall-crossing
da  (-K_M)^3 + 4 e(M) = 80 != 72, lo que excluye P(T_{P^2}).  Y una camara
vacia existe exactamente cuando algun ruling F de X tiene c1.F IMPAR (ver
empty_chambers.py, 407/407).  Luego el regimen abierto es

    c1.F PAR para TODO ruling F de X,

o sea c1 en el NUCLEO de  Pic/2 -> F_2^r,  c1 |-> (c1.F_i).  Junto con
dim M = 3  <=>  4c2 - c1^2 = 6  <=>  c1^2 = 2 mod 4,  c2 = (6 + c1^2)/4.
Sobre F_a eso es imposible (c1 = a.f + b.s da c1^2 = 2ab - a b^2, que con
b = c1.f par queda = 0 mod 4), asi que el regimen empieza en rho(X) = 4.

LOS DOS TESTS
  1. Numeros de Chern: e(M) de los Betti (ensamblaje BB sobre COMPONENTES
     conexas) y (-K_M)^3 por localizacion de Atiyah-Bott con dos xi distintos.
     Si (-K)^3 + 4e != 72, no es P(T_{P^2}).
  2. Sistema de raices: si M = P(T_{P^2}), el toro cubre un toro maximal de
     PGL_3, hay exactamente 6 puntos fijos y los pesos tangentes en cada uno
     son {w(alpha), w(beta), w(alpha+beta)} para w en S_3.  Consecuencias
     comprobables e invariantes por GL_2(Z):
       (2a) en cada punto, UN peso es la suma de los otros dos;
       (2b) globalmente solo hay 3 clases de pesos salvo signo;
       (2c) esas 3 clases cumplen gamma_3 = gamma_1 + gamma_2 (salvo signo);
       (2d) los pesos son primitivos (si aparece 2.alpha el toro actuaria por
            un doble recubrimiento en esa curva y no es la accion de PGL_3).
     Un solo punto fijo que falle (2a) excluye P(T_{P^2}).

    python find_PT_P2.py
    python find_PT_P2.py --max-rays 7 --md 8
"""
import argparse
import io
import json
import os
import sys
from contextlib import redirect_stdout
from itertools import permutations, product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from empty_chambers import rulings                        # noqa: E402

TARGET_BETTI = {0: 1, 2: 2, 4: 2, 6: 1}
TARGET_E = 6
TARGET_VOL = 48
TARGET_CHERN = 72                                          # (-K)^3 + 4e


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def norm_sign(w):
    for c in w:
        if c != 0:
            return tuple(w) if c > 0 else tuple(-x for x in w)
    return tuple(w)


def primitive(w):
    from math import gcd
    g = 0
    for x in w:
        g = gcd(g, abs(int(x)))
    return g in (0, 1)


# ------------------------------------------------------------ test 2
def root_system_test(points):
    """points: lista de listas de pesos tangentes.  Devuelve (ok, motivos)."""
    why = []
    if len(points) != 6:
        why.append("hay %d puntos fijos, no 6" % len(points))
    for i, ws in enumerate(points):
        if len(ws) != 3:
            why.append("p%d tiene %d pesos, no 3" % (i + 1, len(ws)))
            continue
        if any(all(c == 0 for c in w) for w in ws):
            why.append("p%d tiene un peso nulo (componente de dim > 0)" % (i + 1))
            continue
        # (2a) uno es la suma de los otros dos
        ok = False
        for a, b, c in permutations(range(3)):
            if tuple(ws[a][j] + ws[b][j] for j in (0, 1)) == tuple(ws[c]):
                ok = True
                break
        if not ok:
            why.append("p%d falla (2a): ningun peso es la suma de los otros "
                       "dos  %s" % (i + 1, [list(w) for w in ws]))
        # (2d) primitividad
        for w in ws:
            if not primitive(w):
                why.append("p%d tiene el peso NO primitivo %s"
                           % (i + 1, list(w)))
    # (2b) y (2c) globales
    cls = sorted({norm_sign(w) for ws in points for w in ws
                  if any(c != 0 for c in w)})
    if len(cls) != 3:
        why.append("hay %d clases de pesos salvo signo, no 3: %s"
                   % (len(cls), [list(c) for c in cls]))
    else:
        ok = False
        for i, j, m in permutations(range(3)):
            for s in (1, -1):
                tot = tuple(cls[i][t] + s * cls[j][t] for t in (0, 1))
                if norm_sign(tot) == cls[m]:
                    ok = True
        if not ok:
            why.append("las 3 clases no cumplen gamma_3 = gamma_1 +- gamma_2:"
                       " %s" % [list(c) for c in cls])
    return (not why), why


# ------------------------------------------------------------ invariantes
def invariants(rays, H, c1, c2, md):
    """(betti, e, vol, motivo_vol, puntos_con_pesos, n_poscomp)."""
    import gkm_kx
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return None, None, None, "vacio", [], 0
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    bet = betti_dict(P_)
    e = sum(bet.values())
    pts, npos = [], 0
    for en in loci:
        if en.get("n_zero", 0) > 0:
            npos += 1
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        pts.append(w)
    if npos:
        return bet, e, None, "%d componentes de dim > 0" % npos, pts, npos
    fps = [gkm_kx.FixedPoint("p%d" % (i + 1), w) for i, w in enumerate(pts)]
    xi = gkm_kx.default_general_weight(2)
    xi2 = gkm_kx.alt_general_weight(2)
    vol, _vals = quiet(gkm_kx.km_top_via_localization, fps, 3, [xi, xi2])
    return bet, e, vol, ("ok" if vol is not None else "los dos xi discrepan"), \
        pts, 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--md", type=int, default=8)
    ap.add_argument("--all-chambers", action="store_true",
                    help="probar todas las camaras, no solo una (el invariante"
                         " (-K)^3 + 4e no cambia entre camaras no vacias)")
    ap.add_argument("--out", default="find_PT_P2.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from exact_chambers import exact_chambers
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data

    print("OBJETIVO  P(T_P2) = Fl(1,2;3):  dim 3, Betti %s, e = %d, "
          "(-K)^3 = %d, (-K)^3+4e = %d, grafo K_{3,3}"
          % (TARGET_BETTI, TARGET_E, TARGET_VOL, TARGET_CHERN))
    print("compara:  V_7 = Bl_pt P^3 tiene los MISMOS Betti y e;  se separan"
          " solo por el volumen (56) y el grafo (prisma)")
    print("")

    rows, seen = [], set()
    n_scan = 0
    for name, rays in surfaces(a.min_rays, a.max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        rs = rulings(sd)
        for c1 in product((0, 1), repeat=k):
            if all(x == 0 for x in c1):
                continue
            if any(iv(list(c1), r["F"]) % 2 for r in rs):
                continue                                  # camara vacia => 80
            c1sq = iv(list(c1), list(c1))
            if (6 + c1sq) % 4:
                continue
            c2 = (6 + c1sq) // 4
            key = (tuple(map(tuple, rays)), tuple(c1), c2)
            if key in seen:
                continue
            seen.add(key)
            try:
                _w, ch = quiet(exact_chambers, rays, list(c1), c2)
            except Exception:                             # noqa: BLE001
                continue
            Hs = [H for _s, H in ch if H is not None]
            if not Hs:
                continue
            n_scan += 1
            for H in (Hs if a.all_chambers else Hs[:1]):
                bet, e, vol, why, pts, npos = invariants(rays, H, c1, c2, a.md)
                if bet is None:
                    continue
                rok, rwhy = root_system_test(pts)
                chern = (vol + 4 * e) if vol is not None else None
                verdict = []
                if bet != TARGET_BETTI:
                    verdict.append("Betti %s != %s"
                                   % (dict(sorted(bet.items())), TARGET_BETTI))
                if e != TARGET_E:
                    verdict.append("e = %d != %d" % (e, TARGET_E))
                if vol is not None and vol != TARGET_VOL:
                    verdict.append("(-K)^3 = %s != %d" % (vol, TARGET_VOL))
                if chern is not None and chern != TARGET_CHERN:
                    verdict.append("(-K)^3+4e = %s != %d"
                                   % (chern, TARGET_CHERN))
                if not rok:
                    verdict.append("test de raices: " + "; ".join(rwhy[:2]))
                rows.append(dict(
                    surface=name, rays=[list(r) for r in rays], c1=list(c1),
                    c2=c2, c1sq=c1sq, rho_X=k, H=H, n_rulings=len(rs),
                    betti={str(x): y for x, y in bet.items()}, e=e,
                    volume=str(vol) if vol is not None else None,
                    vol_status=why, chern=str(chern) if chern is not None
                    else None, n_fixed=len(pts), n_poscomp=npos,
                    root_test=rok, root_why=rwhy[:4],
                    is_PT_P2=(not verdict), why_not=verdict))
                if not verdict:
                    print("  *** CANDIDATO A P(T_P2) ***  %s c1=%s c2=%d H=%s"
                          % (name, list(c1), c2, H))

    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)

    hits = [r for r in rows if r["is_PT_P2"]]
    print("")
    print("=" * 74)
    print("casos en el regimen abierto (c1.F par para todo ruling, dim M = 3)"
          ": %d" % n_scan)
    print("evaluados (camara x caso): %d" % len(rows))
    print("CANDIDATOS a P(T_P2): %d" % len(hits))
    print("")
    agg = {}
    for r in rows:
        key = (tuple(sorted(r["betti"].items())), r["e"], r["volume"],
               r["n_fixed"])
        agg[key] = agg.get(key, 0) + 1
    print("  firmas observadas  (Betti, e, (-K)^3, #puntos fijos) -> casos")
    for key in sorted(agg, key=lambda z: -agg[z]):
        print("    Betti=%s e=%s (-K)^3=%s pts=%s   ->  %d"
              % (dict(key[0]), key[1], key[2], key[3], agg[key]))
    print("")
    firstwhy = {}
    for r in rows:
        if r["why_not"]:
            firstwhy[r["why_not"][0]] = firstwhy.get(r["why_not"][0], 0) + 1
    print("  primer motivo de exclusion -> casos")
    for w in sorted(firstwhy, key=lambda z: -firstwhy[z]):
        print("    %-58s %d" % (w[:58], firstwhy[w]))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
