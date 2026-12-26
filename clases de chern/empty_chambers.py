"""
empty_chambers.py -- busca (X, c1, c2) con M_H(2,c1,c2) VACIO EN TODAS LAS
CAMARAS, y contrasta la conjetura

    todas las camaras vacias   <=>   no hay ruling F de X con c1.F impar

RULINGS DE UNA SUPERFICIE TORICA.  Un morfismo torico X -> P^1 es una
sobreyeccion N -> N/Zv = Z que manda el abanico de X al abanico de P^1.  Eso
obliga a que v y -v sean AMBOS rayos de Sigma (si no, el abanico imagen no es
completo o algun cono se parte).  Luego:

    rulings  <-->  pares de rayos ANTIPODALES  +-v

y la clase de la fibra es, con u el generador primitivo de v^perp en M,

    F = sum_rho  max( <u, v_rho>, 0 ) . D_rho

(la fibra sobre 0; los rayos con <u,.> = 0, o sea +-v, dan las secciones).
Se verifica en cada caso que F^2 = 0 y -K.F = 2, que es lo que caracteriza la
fibra de una fibracion en P^1.  No hace falta enumerar en una caja.

VACUIDAD.  M es proyectivo con accion de T, asi que M = vacio <=> M^T = vacio,
y M^T lo da la enumeracion de Klyachko.  Por eso la vacuidad SI se detecta
toricamente.  Se enumera hasta la cota demostrada de los Delta_i
(effective_bound.py), asi que total = 0 es una demostracion.  Solo con mas de
effective_bound.MAX_RAYS rayos se usa el criterio antiguo: total = 0 con
--md y con --md-check, que es heuristico.

NORMALIZACION.  Torcer E -> E (x) L da M(2,c1,c2) = M(2,c1+2L,c2+L.c1+L^2),
asi que basta c1 en {0,1}^k.  La condicion de paridad c1.F mod 2 solo depende
de c1 mod 2, consistente con eso.

    python empty_chambers.py                      # barrido por defecto
    python empty_chambers.py --max-rays 5 --c2-max 4
    python empty_chambers.py --only-nontrivial    # solo dim esperada >= 0
"""
import argparse
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from itertools import product
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# --------------------------------------------------------------- rulings
def rulings(sd):
    """[(v, u, F_en_base_picard, F2, mKF)] uno por par de rayos antipodales."""
    rays = [tuple(r) for r in sd["rays"]]
    D, iv, k = sd["D"], sd["iv"], sd["k"]
    mK = [sum(D[i][l] for i in range(len(rays))) for l in range(k)]
    out, seen = [], set()
    for v in rays:
        nv = (-v[0], -v[1])
        if nv not in rays:
            continue
        key = tuple(sorted((v, nv)))
        if key in seen:
            continue
        seen.add(key)
        # u primitivo con <u, v> = 0:  v = (a,b)  ->  u = (-b, a)/gcd
        a, b = v
        g = gcd(abs(a), abs(b)) or 1
        u = (-b // g, a // g)
        F = [0] * k
        for i, w in enumerate(rays):
            c = u[0] * w[0] + u[1] * w[1]
            if c > 0:
                for l in range(k):
                    F[l] += c * D[i][l]
        out.append(dict(v=v, u=u, F=F, F2=iv(F, F), mKF=iv(mK, F)))
    return out


def ruling_report(sd, c1):
    rs = rulings(sd)
    iv = sd["iv"]
    for r in rs:
        r["c1F"] = iv(c1, r["F"])
        r["odd"] = bool(r["c1F"] % 2)
        r["is_fibre"] = (r["F2"] == 0 and r["mKF"] == 2)
    return rs


# --------------------------------------------------------------- vacuidad
def chamber_status(rays, c1, c2, md, md_check, budget):
    """[(signos, H, total)] por camara; total = numero de loci de M^T."""
    from exact_chambers import exact_chambers
    from effective_bound import MAX_RAYS, ray_bounds
    from loci_cache import get_loci
    try:
        _walls, ch = quiet(exact_chambers, rays, list(c1), c2)
    except Exception as e:                                # noqa: BLE001
        return None, "exact_chambers fallo: %s" % e
    out = []
    t0 = time.time()
    for signs, H in ch:
        if H is None:
            out.append((signs, None, None))              # sin H impar
            continue
        if time.time() - t0 > budget:
            return None, "presupuesto agotado"
        proven = len(rays) <= MAX_RAYS
        box = ray_bounds(rays, H, c1, c2) if proven else md
        d = quiet(get_loci, rays, list(H), list(c1), c2, box, verbose=False)
        tot = d["total"]
        if tot == 0 and not proven:
            d2 = quiet(get_loci, rays, list(H), list(c1), c2, md_check,
                       verbose=False)
            if d2["total"] != 0:
                tot = d2["total"]                        # era truncamiento
        out.append((signs, list(H), tot))
    return out, None


# --------------------------------------------------------------- barrido
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-rays", type=int, default=5)
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--c2-min", type=int, default=-2)
    ap.add_argument("--c2-max", type=int, default=4)
    ap.add_argument("--md", type=int, default=6)
    ap.add_argument("--md-check", type=int, default=8)
    ap.add_argument("--budget", type=float, default=90.0)
    ap.add_argument("--only-nontrivial", action="store_true",
                    help="solo dimension esperada >= 0")
    ap.add_argument("--only-no-odd-ruling", action="store_true",
                    help="solo c1 sin ningun ruling F con c1.F impar (el"
                         " regimen donde la conjetura permite el vacio)")
    ap.add_argument("--out", default="empty_chambers.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data

    surfs = [(n, r) for n, r in surfaces(a.min_rays, a.max_rays)]
    print("superficies: %d" % len(surfs))
    from effective_bound import MAX_RAYS
    print("vacuidad: demostrada (cota teorica de los Delta_i) hasta %d rayos; "
          "heuristica por encima" % MAX_RAYS)

    rows = []
    for name, rays in surfs:
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        rs_any = rulings(sd)
        for c1 in product((0, 1), repeat=k):
            # c1 = 0 mod 2 (o sea c1 = 0 tras torcer): entonces c1.H es PAR
            # para todo H, hay semiestables estrictos y M^s no es propio, asi
            # que "sin punto fijo estable" NO implica "sin estable".  La
            # vacuidad solo es rigurosa con c1.H impar.
            if all(x == 0 for x in c1):
                continue
            rs = ruling_report(sd, list(c1))
            has_odd = any(r["odd"] for r in rs)
            if a.only_no_odd_ruling and has_odd:
                continue
            c1sq = iv(list(c1), list(c1))
            for c2 in range(a.c2_min, a.c2_max + 1):
                delta = 4 * c2 - c1sq
                expdim = delta - 3
                if a.only_nontrivial and expdim < 0:
                    continue
                st, err = chamber_status(rays, c1, c2, a.md, a.md_check,
                                         a.budget)
                if st is None:
                    continue
                good = [t for _s, H, t in st if H is not None]
                n_ch = len(st)
                n_noodd = sum(1 for _s, H, _t in st if H is None)
                all_empty = bool(good) and all(t == 0 for t in good)
                rows.append(dict(
                    surface=name, rays=[list(r) for r in rays],
                    c1=list(c1), c2=c2, c1sq=c1sq, delta=delta,
                    expdim=expdim, k=k,
                    n_chambers=n_ch, n_with_odd_H=len(good),
                    n_without_odd_H=n_noodd,
                    totals=good, all_empty=all_empty,
                    n_rulings=len(rs), has_odd_ruling=has_odd,
                    rulings=[dict(v=list(r["v"]), F=r["F"], F2=r["F2"],
                                  mKF=r["mKF"], c1F=r["c1F"],
                                  odd=r["odd"], is_fibre=r["is_fibre"])
                             for r in rs]))
                print("  %-8s c1=%s c2=%-3d  D=%-3d expdim=%-3d  cam=%-3d "
                      "vacias=%-3d  %-10s rulings=%d impar=%s"
                      % (name, list(c1), c2, delta, expdim, n_ch,
                         sum(1 for t in good if t == 0),
                         "TODAS VACIAS" if all_empty else "",
                         len(rs), has_odd))

    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)

    # ------------------------------------------------------- tabla cruzada
    print("")
    print("=" * 76)
    print("TABLA CRUZADA   (filas: todas las camaras vacias; cols: hay ruling"
          " con c1.F impar)")
    # solo donde la pregunta tiene contenido: dimension esperada >= 0 (si no,
    # Bogomolov ya fuerza el vacio) y al menos una camara con H impar
    rel = [r for r in rows if r["expdim"] >= 0 and r["n_with_odd_H"] > 0]
    print("  (restringido a expdim >= 0 y alguna camara con H impar: %d de %d"
          " casos)" % (len(rel), len(rows)))
    tab = {}
    for r in rel:
        tab[(r["all_empty"], r["has_odd_ruling"])] = \
            tab.get((r["all_empty"], r["has_odd_ruling"]), 0) + 1
    print("                      ruling impar: SI      NO")
    for ae in (True, False):
        print("  todas vacias %-4s        %-12d    %d"
              % ("SI" if ae else "NO",
                 tab.get((ae, True), 0), tab.get((ae, False), 0)))

    print("")
    print("CONTRAEJEMPLOS a  'todas vacias => no hay ruling impar' :")
    bad = [r for r in rel if r["all_empty"] and r["has_odd_ruling"]]
    for r in bad[:15]:
        print("  %-8s c1=%s c2=%d  D=%d expdim=%d"
              % (r["surface"], r["c1"], r["c2"], r["delta"], r["expdim"]))
    print("  total %d" % len(bad))

    print("")
    print("CONTRAEJEMPLOS a  'no hay ruling impar => todas vacias' :")
    bad2 = [r for r in rel if (not r["all_empty"]) and not r["has_odd_ruling"]]
    for r in bad2[:15]:
        print("  %-8s c1=%s c2=%d  D=%d expdim=%d  totales=%s"
              % (r["surface"], r["c1"], r["c2"], r["delta"], r["expdim"],
                 r["totals"][:6]))
    print("  total %d" % len(bad2))

    print("")
    print("=" * 76)
    print("TODAS LAS CAMARAS VACIAS  con dimension esperada >= 0  (lo pedido)")
    hits = [r for r in rows if r["all_empty"] and r["expdim"] >= 0]
    for r in hits:
        print("  %-8s rayos=%s" % (r["surface"], r["rays"]))
        print("           c1=%s c2=%d  c1^2=%d  D=4c2-c1^2=%d  expdim=%d  "
              "camaras=%d" % (r["c1"], r["c2"], r["c1sq"], r["delta"],
                              r["expdim"], r["n_chambers"]))
        for ru in r["rulings"]:
            print("           ruling v=%s  F=%s  F^2=%d  -K.F=%d  c1.F=%d %s"
                  % (ru["v"], ru["F"], ru["F2"], ru["mKF"], ru["c1F"],
                     "IMPAR" if ru["odd"] else "par"))
        if not r["rulings"]:
            print("           (sin rulings)")
    print("  total %d" % len(hits))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
