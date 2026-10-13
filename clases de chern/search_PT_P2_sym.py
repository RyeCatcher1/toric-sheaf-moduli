"""
search_PT_P2_sym.py -- busqueda de  M_H(2,c1,c2) = P(T_{P^2}) = Fl(1,2;3)
en abanicos SIMETRICOS con muchos rayos.

POR QUE SIMETRICOS.  P(T_P2) tiene grupo de Weyl S_3, su grafo GKM es el grafo
de Cayley de S_3 (= K_{3,3}) y el test de raices exige exactamente TRES clases
de pesos tangentes salvo signo con gamma_3 = gamma_1 + gamma_2, o sea un
sistema de raices A_2.  Un abanico con simetria Z/3 o Z/6 es el sitio natural
para que eso aparezca.

POR QUE ES CORTA.  Por la restriccion cristalografica, las rotaciones de orden
finito de Z^2 solo tienen orden 1, 2, 3, 4 o 6.  Se cierran unos pocos rayos
generadores bajo la rotacion y se exige ademas que

    c1  y  H  sean CONSTANTES EN LAS ORBITAS DE RAYOS,

que es la condicion para que el moduli herede la simetria.  Eso reduce el
espacio de c1 de 2^rho a 2^(#orbitas): con 12 rayos y Z/6 son 2 orbitas, o sea
3 clases no nulas en vez de 1023.

dim M = 3  <=>  4c2 - c1^2 = 6  <=>  c1^2 = 2 mod 4,  c2 = (6+c1^2)/4.

    python search_PT_P2_sym.py
    python search_PT_P2_sym.py --md 5 --md-max 8 --list
"""
import argparse
import io
import json
import math
import os
import sys
from contextlib import redirect_stdout
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from search_PT_P2 import localize_robust, is_valid                # noqa: E402
from find_PT_P2 import root_system_test                           # noqa: E402

PT_E, PT_VOL = 6, 48

# rotaciones de orden finito de Z^2 (restriccion cristalografica)
ROT = {
    2: ((-1, 0), (0, -1)),
    3: ((0, -1), (1, -1)),
    4: ((0, -1), (1, 0)),
    6: ((1, -1), (1, 0)),
}

# (etiqueta, orden de la rotacion, rayos generadores)
FAMILIES = [
    ("Z/3  3 rayos  (P^2)",        3, [(1, 0)]),
    ("Z/6  6 rayos  (dP6)",        6, [(1, 0)]),
    ("Z/4  4 rayos  (F_0)",        4, [(1, 0)]),
    ("Z/3  6 rayos",               3, [(1, 0), (1, 1)]),
    ("Z/4  8 rayos",               4, [(1, 0), (1, 1)]),
    ("Z/3  9 rayos",               3, [(1, 0), (2, 1), (1, 1)]),
    ("Z/6  12 rayos",              6, [(1, 0), (2, 1)]),
    ("Z/3  12 rayos",              3, [(1, 0), (2, 1), (1, 1), (1, 2)]),
    ("Z/6  12 rayos (b)",          6, [(1, 0), (3, 1)]),
    ("Z/4  12 rayos",              4, [(1, 0), (2, 1), (1, 1)]),
]


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def apply_rot(R, v):
    return (R[0][0] * v[0] + R[0][1] * v[1], R[1][0] * v[0] + R[1][1] * v[1])


def closure(gens, R, order):
    S = set()
    for g in gens:
        v = tuple(g)
        for _ in range(order):
            S.add(v)
            v = apply_rot(R, v)
    return sorted(S, key=lambda w: math.atan2(w[1], w[0]))


def orbits(rays, R, order):
    """Particion de los indices de rayos en orbitas de la rotacion."""
    idx = {v: i for i, v in enumerate(rays)}
    seen, out = set(), []
    for i, v in enumerate(rays):
        if i in seen:
            continue
        orb, w = [], v
        for _ in range(order):
            j = idx.get(w)
            if j is None:
                return None                       # no es invariante
            if j not in orb:
                orb.append(j)
            w = apply_rot(R, w)
        for j in orb:
            seen.add(j)
        out.append(sorted(orb))
    return out


def build(label, order, gens):
    """-> (rays, orbitas, surface_data) o None si no es liso/completo."""
    from toric_cert import selfints, surface_data
    R = ROT[order]
    rays = closure(gens, R, order)
    if len(rays) < 3 or selfints(rays) is None:
        return None
    orb = orbits(rays, R, order)
    if orb is None:
        return None
    try:
        sd = surface_data(rays)
    except Exception:                                     # noqa: BLE001
        return None
    return rays, orb, sd


def measure(rays, H, c1, c2, md):
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return dict(n_loci=0, e=None, betti=None, volume=None, root_ok=False,
                    why="camara vacia", n_poscomp=0)
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    bet = betti_dict(P_)
    pts, npos = [], 0
    for en in loci:
        if en.get("n_zero", 0) > 0:
            npos += 1
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        pts.append(w)
    vol, why, _v = localize_robust(pts, 3)
    rok, rwhy = root_system_test(pts)
    return dict(n_loci=len(loci), e=sum(bet.values()),
                betti={str(k): v for k, v in bet.items()},
                volume=str(vol) if vol is not None else None,
                root_ok=rok, root_why=rwhy[:3], why=why, n_poscomp=npos)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md", type=int, default=4)
    ap.add_argument("--md-max", type=int, default=7)
    ap.add_argument("--hmax", type=int, default=4,
                    help="coeficiente maximo de H por orbita")
    ap.add_argument("--list", action="store_true",
                    help="solo listar los abanicos y el tamano del espacio")
    ap.add_argument("--out", default="search_PT_P2_sym.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    print("P(T_P2): (-K)^3=48, e=6, 3 clases de pesos con g3=g1+g2 (A_2).")
    print("c1 y H constantes en las orbitas de rayos (el moduli hereda la")
    print("simetria).  dim M = 3 fuerza c1^2 = 2 mod 4 y c2 = (6+c1^2)/4.")
    print("")
    built, total_cases = [], 0
    for label, order, gens in FAMILIES:
        b = build(label, order, gens)
        if b is None:
            print("  %-26s -> no liso/completo, descartado" % label)
            continue
        rays, orb, sd = b
        k, iv, D = sd["k"], sd["iv"], sd["D"]
        ncl = 0
        for bits in product((0, 1), repeat=len(orb)):
            if not any(bits):
                continue
            c1 = [0] * k
            for bit, o in zip(bits, orb):
                if bit:
                    for i in o:
                        for l in range(k):
                            c1[l] += D[i][l]
            if (6 + iv(c1, c1)) % 4 == 0:
                ncl += 1
        print("  %-26s %2d rayos, rho=%-2d %d orbitas %-22s -> %d c1 utiles"
              % (label, len(rays), k, len(orb),
                 str([len(o) for o in orb]), ncl))
        built.append((label, order, rays, orb, sd))
        total_cases += ncl
    print("")
    print("  espacio total: %d pares (c1,c2) simetricos" % total_cases)
    if a.list:
        return 0

    rows, cands = [], []
    for label, order, rays, orb, sd in built:
        k, iv, D, e = sd["k"], sd["iv"], sd["D"], sd["e"]
        for bits in product((0, 1), repeat=len(orb)):
            if not any(bits):
                continue
            c1 = [0] * k
            for bit, o in zip(bits, orb):
                if bit:
                    for i in o:
                        for l in range(k):
                            c1[l] += D[i][l]
            c1sq = iv(c1, c1)
            if (6 + c1sq) % 4:
                continue
            c2 = (6 + c1sq) // 4
            # H simetrico: coeficientes constantes por orbita, amplio, c1.H impar
            Hs = []
            for co in product(range(1, a.hmax + 1), repeat=len(orb)):
                Hd = [0] * k
                for cc, o in zip(co, orb):
                    for i in o:
                        for l in range(k):
                            Hd[l] += cc * D[i][l]
                if not all(iv(Hd, D[i]) > 0 for i in range(e)):
                    continue
                if iv(c1, Hd) % 2 == 0:
                    continue
                Hs.append((list(co), Hd))
            if not Hs:
                continue
            co, H = Hs[0]
            m = measure(rays, H, c1, c2, a.md)
            md_used = a.md
            while md_used < a.md_max and m["n_loci"] and not is_valid(m):
                md_used += 1
                m = measure(rays, H, c1, c2, md_used)
            rec = dict(family=label, order=order, rays=[list(r) for r in rays],
                       rho=k, orbit_bits=list(bits), c1=c1, c1sq=c1sq, c2=c2,
                       H=H, H_orbit=co, md=md_used,
                       valid=is_valid(m) if m["n_loci"] else True, **m)
            rec["chern"] = (int(m["volume"]) + 4 * m["e"]
                            if m["volume"] is not None and m["e"] else None)
            rows.append(rec)
            tag = ""
            if m["root_ok"]:
                tag = "  <<<<<<<<<< TEST DE RAICES PASA"
                cands.append(rec)
            elif m["e"] == PT_E and m["volume"] == str(PT_VOL):
                tag = "  <<<<<<<<<< e=6 y (-K)^3=48"
                cands.append(rec)
            elif rec["chern"] is not None and rec["chern"] != 80:
                tag = "  <<<<<<<<<< INVARIANTE != 80 (chern=%s)" % rec["chern"]
                cands.append(rec)
            print("  %-26s c1=%-22s c2=%-3d md=%-2d loci=%-4s e=%-5s "
                  "(-K)^3=%-6s chern=%-5s val=%-5s%s"
                  % (label, str(c1), c2, md_used, m["n_loci"], m["e"],
                     m["volume"], rec["chern"], rec["valid"], tag),
                  flush=True)

    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)
    ev = [r for r in rows if r["valid"] and r["chern"] is not None]
    print("")
    print("=" * 74)
    print("casos corridos: %d   con datos validos: %d" % (len(rows), len(ev)))
    print("pasan el test de raices : %d" % sum(1 for r in rows if r["root_ok"]))
    print("violaciones de chern=80 : %d" % sum(1 for r in ev
                                               if r["chern"] != 80))
    agg = {}
    for r in ev:
        agg[(r["chern"], r["e"], r["volume"])] = \
            agg.get((r["chern"], r["e"], r["volume"]), 0) + 1
    print("")
    print("  (chern, e, (-K)^3) -> casos")
    for kk in sorted(agg, key=lambda z: -agg[z]):
        print("    %-28s %d" % (str(kk), agg[kk]))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
