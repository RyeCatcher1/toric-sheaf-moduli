"""
rank_survey.py -- poblacion CACHEADA de moduli + estadistica del RANGO del
toro que actua efectivamente.

Dos modos, para no tener que recalcular nada al cambiar de pregunta:

    python rank_survey.py build  --n 300 --seed 1     # calcula y CACHEA
    python rank_survey.py survey                      # estadistica, instantaneo
    python rank_survey.py survey --flags              # solo lo sospechoso

LA CANTIDAD QUE SE MIDE.  Sea K el subgrupo de T que actua trivialmente en M.
En un punto fijo p con pesos tangentes chi_1..chi_n,

    K  =  interseccion de los ker(chi_l)    (linealizacion equivariante)

y por tanto  rango(span de los pesos en p) = rango de T/K = rango del toro que
actua efectivamente.  Si M es CONEXA ese rango es el MISMO en todos los puntos
fijos: si K actua trivialmente en T_pM, actua trivialmente en un entorno de p,
luego M^K contiene un abierto, es cerrado, y la componente de p en M^K es
abierta porque T_p(M^K) = T_pM; por conexion M^K = M.

    ===> RANGO MIXTO ENTRE COMPONENTES ES IMPOSIBLE.  Si aparece, es una
         BANDERA ROJA, no un fenomeno nuevo.  Sospechosos, en orden:
           1. enumeracion TRUNCADA (max_delta corto): el sintoma habitual.
              Se detecta con P_t no palindromico / b_0 != 1 / e impar.
           2. estratos de borde contados como componentes (usar
              component_structure, no la lista cruda de loci).
           3. pesos de Ext^1 mal calculados en algun estrato.
           4. M realmente disconexa (posible en principio; nunca observado).

Ademas del rango se guarda el INDICE del retículo generado por los pesos
dentro de Z^2.  Si el rango es 2 el nucleo K es finito y ese indice es |K|:
indice > 1 significa que T actua a traves de T/mu_k, lo que produce pesos NO
primitivos -- exactamente lo que rompe el test de raices de A_2.
"""
import argparse
import io
import json
import os
import random
import sys
import time
from contextlib import redirect_stdout
from itertools import product
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

CACHE = os.path.join(HERE, "rank_survey_population.json")


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


# ----------------------------------------------------------------- rango
def weight_rank(ws):
    """(rango, indice del span en Z^2).  indice = 0 si el rango < 2."""
    nz = [w for w in ws if w != (0, 0)]
    if not nz:
        return 0, 0
    r = 1
    for i in range(len(nz)):
        for j in range(i + 1, len(nz)):
            if nz[i][0] * nz[j][1] - nz[i][1] * nz[j][0] != 0:
                r = 2
                break
        if r == 2:
            break
    if r == 1:
        return 1, 0
    # indice = gcd de todos los menores 2x2 (= |Z^2 / span|)
    g = 0
    for i in range(len(nz)):
        for j in range(i + 1, len(nz)):
            g = gcd(g, abs(nz[i][0] * nz[j][1] - nz[i][1] * nz[j][0]))
    return 2, g


def parallel_pairs(ws):
    """Pares de pesos no nulos PARALELOS.  > 0 rompe la condicion GKM."""
    nz = [w for w in ws if tuple(w) != (0, 0)]
    n = 0
    for i in range(len(nz)):
        for j in range(i + 1, len(nz)):
            if nz[i][0] * nz[j][1] - nz[i][1] * nz[j][0] == 0:
                n += 1
    return n


def nonprimitive(ws):
    """Pesos individualmente NO primitivos (gcd de sus entradas > 1).

    OJO: es independiente del indice del span.  La tabla K_{3,3} que trajo
    Mateo tenia pesos (0,2), (2,-2), (2,0) no primitivos y sin embargo el span
    era todo Z^2 (indice 1), porque tambien aparecian (1,0) y (0,1).  Son dos
    patologias distintas y conviene separarlas.
    """
    out = 0
    for w in ws:
        if tuple(w) == (0, 0):
            continue
        if gcd(abs(int(w[0])), abs(int(w[1]))) > 1:
            out += 1
    return out


def valid_betti(bet):
    """b_0 = 1, P_t palindromico y -- SOLO en dimension IMPAR -- e par.

    Por dualidad de Poincare b_{2i} = b_{2n-2i}, asi que e = sum b_{2i} es par
    exactamente cuando n es impar (en dim 3: e = 2 + 2 b_2).  En dim 2
    e = 2 + b_2 puede ser IMPAR -- P^2 tiene e = 3 -- asi que exigir e par en
    toda dimension marcaba superficies buenas como truncadas.
    """
    if not bet:
        return False
    top = max(bet)
    if bet.get(0, 0) != 1:
        return False
    if any(bet.get(k, 0) != bet.get(top - k, 0) for k in bet):
        return False
    n = top // 2
    return (sum(bet.values()) % 2 == 0) if n % 2 else True


# ----------------------------------------------------------------- un caso
def one(rays, H, c1, c2, md, md_max):
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    from toric_cert import component_structure
    bet, loci, cur = {}, [], md
    while True:
        d = quiet(get_loci, rays, list(H), list(c1), c2, cur, verbose=False)
        loci = [en for L in d["layers"] for en in L["entries"]]
        if not loci:
            return dict(n_loci=0, empty=True)
        P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
        bet = betti_dict(P_)
        if valid_betti(bet) or cur >= md_max:
            break
        cur += 1
    try:
        cs = quiet(component_structure, rays, list(H), loci)
        roles = [r.get("role") for r in cs["roles"]]
    except Exception:                                     # noqa: BLE001
        roles = [None] * len(loci)
    comps = []
    for en, role in zip(loci, roles):
        if role == "borde":
            continue                                      # no es componente
        ws = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                ws.extend([tuple(int(x) for x in kk)] * m)
        r, idx = weight_rank(ws)
        comps.append(dict(role=role, n_zero=en.get("n_zero"),
                          n_plus=en.get("n_plus"), rank=r, index=idx,
                          n_w=len(ws), weights=[list(w) for w in ws]))
    return dict(n_loci=len(loci), empty=False, md=cur,
                betti={str(k): v for k, v in bet.items()},
                e=sum(bet.values()), dimM=(max(bet) // 2) if bet else None,
                valid=valid_betti(bet), components=comps)


def work(job):
    """UNA FILA POR CAMARA.  El moduli CAMBIA entre camaras (lo verificamos:
    P^2 <-> F_1 en dim 2, P^3 <-> V_7 <-> (P^1)^3 en dim 3), asi que una sola
    camara por caso no permite preguntar "en alguna camara ...".  Se guarda
    tambien (-K)^dim por localizacion robusta, que es lo que cierra la
    identificacion de P^n (perfil de Betti (1,..,1) es necesario, no
    suficiente)."""
    name, rays, c1, c2, md, md_max, max_ch = job
    from exact_chambers import exact_chambers
    from search_PT_P2 import localize_robust
    from toric_cert import surface_data
    try:
        sd = surface_data(rays)
        _w, ch = quiet(exact_chambers, rays, list(c1), c2)
    except Exception as ex:                               # noqa: BLE001
        return [dict(surface=name, c1=c1, c2=c2, skip=type(ex).__name__)]
    Hs = [(sg, H) for sg, H in ch if H is not None]
    if not Hs:
        return [dict(surface=name, c1=c1, c2=c2,
                     skip="ninguna camara con H impar")]
    case_id = "%s|%s|%s" % (tuple(map(tuple, rays)), tuple(c1), c2)
    out = []
    for sg, H in (Hs if not max_ch else Hs[:max_ch]):
        r = one(rays, H, c1, c2, md, md_max)
        vol = None
        if r.get("components"):
            pts = [c["weights"] for c in r["components"]]
            dimM = r.get("dimM")
            if dimM:
                v, _why, _vals = localize_robust(
                    [[tuple(w) for w in p] for p in pts], dimM)
                vol = str(v) if v is not None else None
        out.append(dict(surface=name, rays=[list(x) for x in rays],
                        rho=sd["k"], c1=c1, c2=c2, H=list(H),
                        chamber="".join("+" if x > 0 else "-" for x in sg),
                        case_id=case_id, n_chambers=len(Hs),
                        volume=vol, **r))
    return out


# ----------------------------------------------------------------- poblacion
def sample(n, seed, min_rays, max_rays, dim_lo, dim_hi):
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data
    rng = random.Random(seed)
    surfs = []
    for nm, rays in surfaces(min_rays, max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        surfs.append((nm, [tuple(x) for x in rays], sd))
    out, seen = [], set()
    guard = 0
    while len(out) < n and guard < 200 * n:
        guard += 1
        nm, rays, sd = rng.choice(surfs)
        k, iv = sd["k"], sd["iv"]
        c1 = [rng.randint(0, 1) for _ in range(k)]
        if not any(c1):
            continue
        c1sq = iv(c1, c1)
        dim = rng.randint(dim_lo, dim_hi)
        if (dim + 3 + c1sq) % 4:
            continue                                      # c2 no entero
        c2 = (dim + 3 + c1sq) // 4
        key = (tuple(map(tuple, rays)), tuple(c1), c2)
        if key in seen:
            continue
        seen.add(key)
        out.append((nm, rays, c1, c2))
    return out


def exhaustive(min_rays, max_rays, dim_lo, dim_hi):
    """TODAS las ternas (X, c1, c2) con dim M en el rango.  No hace falta
    muestrear: con 4..6 rayos y dim en [2,4] son 760, y las camaras de cada
    una salen EXACTAS de exact_chambers (LP racional), sin caja ni rejilla."""
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data
    out, seen = [], set()
    for nm, rays in surfaces(min_rays, max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        rr = [tuple(x) for x in rays]
        for c1 in product((0, 1), repeat=k):
            if not any(c1):
                continue
            q = iv(list(c1), list(c1))
            for dim in range(dim_lo, dim_hi + 1):
                if (dim + 3 + q) % 4:
                    continue
                c2 = (dim + 3 + q) // 4
                key = (tuple(rr), tuple(c1), c2)
                if key in seen:
                    continue
                seen.add(key)
                out.append((nm, rr, list(c1), c2))
    return out


def build(a):
    jobs0 = (exhaustive(a.min_rays, a.max_rays, a.dim_lo, a.dim_hi)
             if a.exhaustive
             else sample(a.n, a.seed, a.min_rays, a.max_rays, a.dim_lo,
                         a.dim_hi))
    jobs = [(nm, r, c1, c2, a.md, a.md_max, a.max_chambers)
            for nm, r, c1, c2 in jobs0]
    old = []
    if os.path.exists(CACHE) and not a.fresh:
        old = json.load(io.open(CACHE, encoding="utf-8"))
        have = {(tuple(map(tuple, r.get("rays") or [])),
                 tuple(r.get("c1") or []), r.get("c2")) for r in old}
        jobs = [j for j in jobs
                if (tuple(map(tuple, j[1])), tuple(j[2]), j[3]) not in have]
        print("  (una fila por CAMARA; hasta %d camaras por caso)"
              % a.max_chambers)
    print("poblacion: %d ya cacheados, %d nuevos a calcular (%d..%d rayos, "
          "dim en [%d,%d]), %d procesos"
          % (len(old), len(jobs), a.min_rays, a.max_rays, a.dim_lo, a.dim_hi,
             a.jobs))
    rows, dead, t0 = list(old), 0, time.time()
    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(work, j) for j in jobs]
        done = 0
        for fu in as_completed(futs):
            done += 1
            try:
                rows.extend(fu.result())
            except Exception:                             # noqa: BLE001
                dead += 1
            if done % 40 == 0:
                print("  [%d/%d] %.0f s" % (done, len(jobs),
                                            time.time() - t0), flush=True)
                json.dump(rows, io.open(CACHE, "w", encoding="utf-8"),
                          indent=1)
            if time.time() - t0 > a.budget:
                print("  presupuesto agotado tras %d" % done)
                break
    json.dump(rows, io.open(CACHE, "w", encoding="utf-8"), indent=1)
    print("")
    print("cacheados %d casos (workers muertos: %d)" % (len(rows), dead))
    print("-> %s" % CACHE)
    return 0


# ----------------------------------------------------------------- encuesta
def survey(a):
    import collections
    if not os.path.exists(CACHE):
        print("no hay poblacion; corre primero:  python rank_survey.py build")
        return 1
    rows = json.load(io.open(CACHE, encoding="utf-8"))
    good = [r for r in rows if r.get("components")]
    print("poblacion cacheada: %d casos   (%d con componentes, %d vacios, "
          "%d saltados)"
          % (len(rows), len(good),
             sum(1 for r in rows if r.get("empty")),
             sum(1 for r in rows if r.get("skip"))))
    print("")
    print("=" * 74)
    print("RANGO DEL TORO EFECTIVO  (= rango del span de los pesos tangentes)")
    perc = collections.Counter()
    percase = collections.Counter()
    idxc = collections.Counter()
    mixed, lowrank = [], []
    for r in good:
        rs = {c["rank"] for c in r["components"]}
        for c in r["components"]:
            perc[c["rank"]] += 1
            if c["rank"] == 2:
                idxc[c["index"]] += 1
        percase[tuple(sorted(rs))] += 1
        if len(rs) > 1:
            mixed.append(r)
        elif rs and max(rs) < 2:
            lowrank.append(r)
    print("")
    print("  por COMPONENTE:")
    for k in sorted(perc):
        print("    rango %d : %5d componentes" % (k, perc[k]))
    print("")
    print("  por CASO (conjunto de rangos que aparecen):")
    for k in sorted(percase, key=lambda z: -percase[z]):
        tag = "  <<<<<< IMPOSIBLE en M conexa" if len(k) > 1 else ""
        print("    %-12s %5d casos%s" % (str(k), percase[k], tag))
    print("")
    print("  indice del span en Z^2, cuando el rango es 2  (= |K|, el nucleo"
          " finito):")
    for k in sorted(idxc):
        tag = "  <- pesos NO primitivos, rompe el test de raices" if k > 1 \
            else "  <- accion efectiva y fiel"
        print("    indice %-3d : %5d componentes%s" % (k, idxc[k], tag))

    print("")
    print("=" * 74)
    print("BANDERA ROJA: casos con RANGO MIXTO entre componentes: %d"
          % len(mixed))
    if mixed:
        print("  (en M conexa es imposible; sospechoso principal = enumeracion"
              " truncada)")
    for r in mixed[:12]:
        rs = collections.Counter(c["rank"] for c in r["components"])
        print("    %-10s rayos=%s" % (r.get("surface"), r.get("rays")))
        print("        c1=%s c2=%s H=%s md=%s  dim=%s  P_t=%s"
              % (r.get("c1"), r.get("c2"), r.get("H"), r.get("md"),
                 r.get("dimM"), r.get("betti")))
        print("        rangos por componente: %s   VALIDO(P_t palindromico,"
              " b_0=1, e par)= %s   <-- si es False, es TRUNCAMIENTO"
              % (dict(rs), r.get("valid")))
    print("")
    print("RANGO NO MAXIMAL (< 2) en todo el caso: %d" % len(lowrank))
    for r in lowrank[:12]:
        print("    %-10s c1=%-18s c2=%-3s dim=%-3s rango=%s  P_t=%s  "
              "componentes=%d"
              % (r.get("surface"), str(r.get("c1")), r.get("c2"),
                 r.get("dimM"),
                 sorted({c["rank"] for c in r["components"]}),
                 r.get("betti"), len(r["components"])))
        for c in r["components"][:4]:
            print("        n_0=%s n_+=%s rango=%s pesos=%s"
                  % (c["n_zero"], c["n_plus"], c["rank"], c["weights"]))

    # ---- recalculado DESDE LA CACHE: la validez se reevalua con el criterio
    # corregido (e par solo en dim impar), y se anaden paralelismo y
    # primitividad, que son las dos patologias que rompen GKM y el test A_2.
    print("")
    print("=" * 74)
    print("GKM: pares de pesos PARALELOS, y pesos NO PRIMITIVOS")
    par_case, np_case = collections.Counter(), collections.Counter()
    for r in good:
        tp = sum(parallel_pairs(c["weights"]) for c in r["components"])
        tn = sum(nonprimitive(c["weights"]) for c in r["components"])
        par_case[min(tp, 6)] += 1
        np_case[min(tn, 6)] += 1
    print("  pares paralelos por caso (6 = 6 o mas):")
    for k in sorted(par_case):
        tag = "  <- GKM limpio" if k == 0 else "  <- el grafo GKM NO aplica"
        print("    %-3s pares : %4d casos%s" % (k, par_case[k], tag))
    print("  pesos no primitivos por caso:")
    for k in sorted(np_case):
        tag = "" if k == 0 else "  <- rompe (2d) del test de raices A_2"
        print("    %-3s pesos : %4d casos%s" % (k, np_case[k], tag))
    print("")
    print("  validez de P_t con el criterio CORREGIDO (e par solo si dim impar):")
    vc = collections.Counter()
    for r in good:
        bet = {int(k): v for k, v in (r.get("betti") or {}).items()}
        vc[(valid_betti(bet), r.get("dimM"))] += 1
    for k in sorted(vc, key=lambda z: (z[1] or 0, z[0])):
        print("    dim=%-3s valido=%-6s -> %d" % (k[1], k[0], vc[k]))

    if not a.flags:
        print("")
        print("=" * 74)
        print("CRUCE: rango vs estructura del locus fijo")
        cc = collections.Counter()
        for r in good:
            npos = sum(1 for c in r["components"] if (c["n_zero"] or 0) > 0)
            niso = len(r["components"]) - npos
            rs = sorted({c["rank"] for c in r["components"]})
            cc[(tuple(rs), niso, npos, r.get("dimM"))] += 1
        print("  (rangos, #aislados, #positivas, dim M) -> casos")
        for k in sorted(cc, key=lambda z: -cc[z])[:16]:
            print("    %-34s %d" % (str(k), cc[k]))
        print("")
        print("  rango vs validez de los Betti:")
        vv = collections.Counter()
        for r in good:
            vv[(tuple(sorted({c["rank"] for c in r["components"]})),
                bool(r.get("valid")))] += 1
        for k in sorted(vv, key=lambda z: -vv[z]):
            print("    rangos=%-10s valido=%-6s -> %d" % (k[0], k[1], vv[k]))
    return 0


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--n", type=int, default=200)
    b.add_argument("--seed", type=int, default=1)
    b.add_argument("--min-rays", type=int, default=4)
    b.add_argument("--max-rays", type=int, default=7)
    b.add_argument("--dim-lo", type=int, default=2)
    b.add_argument("--dim-hi", type=int, default=5)
    b.add_argument("--md", type=int, default=4)
    b.add_argument("--md-max", type=int, default=7)
    b.add_argument("--jobs", type=int, default=2)
    b.add_argument("--budget", type=float, default=1500.0)
    b.add_argument("--fresh", action="store_true")
    b.add_argument("--max-chambers", type=int, default=0,
                   help="0 = TODAS las camaras (sin tope)")
    b.add_argument("--exhaustive", action="store_true",
                   help="todas las ternas (X,c1,c2), sin muestreo")
    s = sub.add_parser("survey")
    s.add_argument("--flags", action="store_true")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass
    return build(a) if a.cmd == "build" else survey(a)


if __name__ == "__main__":
    sys.exit(main())
