"""
example_Bl6_dP6.py -- descripcion completa del moduli para

    X  = dP_6 explotada en sus 6 puntos fijos del toro  (12 rayos, rho = 10)
    c1 = D = E_1 + ... + E_6   (suma de las 6 excepcionales)
    c2 = 0

Las E_i son disjuntas y E_i^2 = -1, luego D^2 = -6 y

    dim M = 4 c2 - c1^2 - 3 = 0 + 6 - 3 = 3 .

O sea cae exactamente en el regimen de P(T_{P^2}), y ademas D es invariante
bajo la Z/6 del abanico, asi que el moduli hereda la simetria.

Se reporta, por CAMARA: numero de estratos, estructura de componentes conexas
(regla max(b-3,0)+n_free = n_0), P_t por ensamblaje BB, validez (b_0=1,
palindromico, e par en dim impar), (-K_M)^3 por localizacion robusta (5 xi en
direcciones distintas + integralidad), rango del toro efectivo, y el test de
raices A_2 que discrimina P(T_{P^2}).

    python example_Bl6_dP6.py --md 4
    python example_Bl6_dP6.py --md 3 --max-chambers 4
"""
import argparse
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from find_PT_P2 import root_system_test                           # noqa: E402
from rank_survey import (nonprimitive, parallel_pairs,            # noqa: E402
                         valid_betti, weight_rank)
from search_PT_P2 import localize_robust                          # noqa: E402

# dP_6 ciclico y sus 6 puntos medios (= los rayos excepcionales)
DP6 = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]
RAYS = [(1, 0), (2, 1), (1, 1), (1, 2), (0, 1), (-1, 1),
        (-1, 0), (-2, -1), (-1, -1), (-1, -2), (0, -1), (1, -1)]


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md", type=int, default=4)
    ap.add_argument("--md-max", type=int, default=6)
    ap.add_argument("--max-chambers", type=int, default=0)
    ap.add_argument("--budget", type=float, default=1200.0)
    ap.add_argument("--out", default="example_Bl6_dP6.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from betti_bb import HD_of, assemble_entries, betti_dict
    from exact_chambers import exact_chambers
    from loci_cache import get_loci
    from toric_cert import component_structure, selfints, surface_data

    si = selfints(RAYS)
    if si is None:
        print("el abanico NO es liso/completo")
        return 1
    sd = surface_data(RAYS)
    D_, iv, k, e = sd["D"], sd["iv"], sd["k"], sd["e"]
    print("=" * 76)
    print("X = Bl_6 dP_6")
    print("  rayos (%d): %s" % (len(RAYS), [list(r) for r in RAYS]))
    print("  autointersecciones: %s" % si)
    print("  rho = %d,  K_X^2 = 12 - %d = %d" % (k, len(RAYS), 12 - len(RAYS)))

    # las excepcionales son los rayos que NO estan en dP_6
    exc = [i for i, r in enumerate(RAYS) if tuple(r) not in DP6]
    print("  excepcionales E_i: indices %s  -> rayos %s"
          % (exc, [list(RAYS[i]) for i in exc]))
    print("  sus autointersecciones: %s  (deben ser todas -1)"
          % [si[i] for i in exc])

    c1 = [0] * k
    for i in exc:
        for l in range(k):
            c1[l] += D_[i][l]
    c1sq = iv(c1, c1)
    print("")
    print("  c1 = D = sum E_i  en la base de Picard: %s" % c1)
    print("  D^2 = %d   (esperado -6: las E_i son disjuntas y E_i^2 = -1)"
          % c1sq)
    for i in exc:
        for j in exc:
            if i < j and iv(D_[i], D_[j]) != 0:
                print("    OJO: E_%d . E_%d = %d != 0"
                      % (i, j, iv(D_[i], D_[j])))
    c2 = 0
    dim = 4 * c2 - c1sq - 3
    print("  c2 = %d   =>  Delta = 4c2 - c1^2 = %d,  dim M = %d"
          % (c2, 4 * c2 - c1sq, dim))
    print("  c1 mod 2 no es cero: %s" % any(x % 2 for x in c1))

    print("")
    print("=" * 76)
    t0 = time.time()
    _w, ch = quiet(exact_chambers, RAYS, c1, c2)
    Hs = [(sg, H) for sg, H in ch if H is not None]
    print("CAMARAS: %d celdas, %d con H entero y c1.H impar   [%.1f s]"
          % (len(ch), len(Hs), time.time() - t0))
    if a.max_chambers:
        Hs = Hs[:a.max_chambers]

    rows = []
    for ci, (sg, H) in enumerate(Hs, 1):
        if time.time() - t0 > a.budget:
            print("  (presupuesto agotado tras %d camaras)" % (ci - 1))
            break
        cur, bet, loci = a.md, {}, []
        while True:
            d = quiet(get_loci, RAYS, list(H), c1, c2, cur, verbose=False)
            loci = [en for L in d["layers"] for en in L["entries"]]
            if not loci:
                break
            P_, _c, _i, _s = assemble_entries(loci, HD_of(RAYS, H))
            bet = betti_dict(P_)
            if valid_betti(bet) or cur >= a.md_max:
                break
            cur += 1
        print("")
        print("-" * 76)
        print("CAMARA %d/%d   signos %s   H = %s   (md = %d)"
              % (ci, len(Hs), "".join("+" if x > 0 else "-" for x in sg),
                 H, cur))
        if not loci:
            print("   VACIA")
            rows.append(dict(H=list(H), empty=True))
            continue
        try:
            cs = quiet(component_structure, RAYS, list(H), loci)
            roles = [r.get("role") for r in cs["roles"]]
        except Exception:                                 # noqa: BLE001
            roles = [None] * len(loci)
        comps, pts = [], []
        for en, role in zip(loci, roles):
            if role == "borde":
                continue
            ws = []
            for kk, m in (en.get("ext1_weights") or {}).items():
                if m > 0:
                    ws.extend([tuple(int(x) for x in kk)] * m)
            r_, idx = weight_rank(ws)
            comps.append(dict(role=role, n_zero=en.get("n_zero"),
                              n_plus=en.get("n_plus"), rank=r_, index=idx,
                              par=parallel_pairs(ws), npr=nonprimitive(ws),
                              weights=[list(w) for w in ws]))
            pts.append(ws)
        niso = sum(1 for c in comps if (c["n_zero"] or 0) == 0)
        npos = len(comps) - niso
        vol, why, _v = localize_robust(pts, dim) if dim > 0 else (None, "", [])
        rok, rwhy = root_system_test(pts)
        ranks = sorted({c["rank"] for c in comps})
        print("   estratos = %d   componentes conexas = %d  (%d aislados + "
              "%d de dim > 0)" % (len(loci), len(comps), niso, npos))
        print("   P_t = %s   e = %d   b_2 = %d   valido = %s"
              % (dict(sorted(bet.items())), sum(bet.values()),
                 bet.get(2, 0), valid_betti(bet)))
        print("   (-K_M)^%d = %s%s" % (dim, vol, "" if vol is not None
                                       else "   [%s]" % why))
        print("   chern = (-K)^3 + 4e = %s"
              % ((vol + 4 * sum(bet.values())) if vol is not None else "?"))
        print("   rango del toro efectivo = %s   pares paralelos = %d   "
              "pesos no primitivos = %d"
              % (ranks, sum(c["par"] for c in comps),
                 sum(c["npr"] for c in comps)))
        print("   test de raices A_2: %s%s"
              % (rok, "" if rok else "   (%s)" % "; ".join(rwhy[:2])))
        for c in comps:
            print("      %-9s n_0=%s n_+=%s rango=%s pesos=%s"
                  % (c["role"], c["n_zero"], c["n_plus"], c["rank"],
                     c["weights"]))
        rows.append(dict(H=list(H), chamber="".join("+" if x > 0 else "-"
                                                    for x in sg),
                         md=cur, n_strata=len(loci), n_iso=niso, n_pos=npos,
                         betti={str(x): y for x, y in bet.items()},
                         e=sum(bet.values()), volume=str(vol), root_ok=rok,
                         ranks=ranks, components=comps))

    json.dump(dict(rays=[list(r) for r in RAYS], selfint=si, rho=k,
                   exceptional=exc, c1=c1, c1sq=c1sq, c2=c2, dim=dim,
                   chambers=rows),
              io.open(os.path.join(HERE, a.out), "w", encoding="utf-8"),
              indent=1)
    print("")
    print("=" * 76)
    ne = [r for r in rows if not r.get("empty")]
    print("RESUMEN: %d camaras evaluadas, %d no vacias" % (len(rows), len(ne)))
    import collections
    for kk, vv in collections.Counter(
            (r.get("e"), r.get("volume"), tuple(r.get("ranks") or []))
            for r in ne).most_common():
        print("   e=%-4s (-K)^3=%-7s rangos=%-7s -> %d camaras"
              % (kk[0], kk[1], str(kk[2]), vv))
    print("   pasan el test de raices: %d" % sum(1 for r in ne
                                                 if r.get("root_ok")))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
