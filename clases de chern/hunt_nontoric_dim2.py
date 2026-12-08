"""
hunt_nontoric_dim2.py -- caza de un moduli de dimension 2 que NO pueda ser
torico.

POR QUE ESE ES EL FILTRO.  Una superficie proyectiva lisa con accion EFECTIVA
de T^2 es torica: el toro es abeliano, asi que los estabilizadores genericos
son todos iguales a un subgrupo fijo K; si K fuese positivo-dimensional
actuaria trivialmente en un abierto denso y por tanto en todo M, contra la
efectividad.  Luego el estabilizador generico es finito, la orbita generica es
de dimension 2, hay orbita densa, y M es torica para T^2/K.

Entonces un moduli de dim 2 NO TORICO exige que la accion NO sea efectiva, o
sea rango del span de los pesos tangentes < 2, o bien locus fijo con
componentes de dimension positiva (ahi el grafo no reconstruye el abanico).
Y si el rango es 2 con puntos aislados, el abanico SE reconstruye
(C^2 = -2 - K_M.C por adjuncion recorriendo el ciclo) y M es torica.

Se marca por tanto:
    RANGO < 2             -> la accion no es efectiva: candidato real
    componentes dim > 0   -> el abanico no se reconstruye
    grafo no ciclico      -> no es el 1-esqueleto de un abanico de superficie
    b_2 >= 4              -> b_2 grande; si ademas falla algo de lo anterior,
                             es el perfil de un dP_5 (b_2 = 5) o peor

dim M = 2  <=>  4c2 - c1^2 = 5  <=>  c1^2 = 3 mod 4,  c2 = (5+c1^2)/4.

NO se enumeran camaras (a rho >= 5 las paredes son inviables): se toman varias
polarizaciones amplias con c1.H impar, obtenidas de un punto interior del cono
nef por LP mas perturbaciones aleatorias.

    python hunt_nontoric_dim2.py --min-rays 5 --max-rays 8 --nH 4
"""
import argparse
import collections
import io
import json
import os
import random
import sys
import time
from contextlib import redirect_stdout
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def weight_rank(ws):
    nz = [w for w in ws if w != (0, 0)]
    if not nz:
        return 0
    for i in range(len(nz)):
        for j in range(i + 1, len(nz)):
            if nz[i][0] * nz[j][1] - nz[i][1] * nz[j][0]:
                return 2
    return 1


def valid2(bet):
    """dim 2: b_0 = 1, palindromico (e puede ser impar: P^2 tiene e = 3)."""
    if not bet:
        return False
    top = max(bet)
    return (top // 2 == 2 and bet.get(0, 0) == 1
            and all(bet.get(x, 0) == bet.get(top - x, 0) for x in bet))


def polarizations(sd, c1, nH, rng):
    from exact_chambers import _to_integer, strictly_feasible
    D, M, iv, k, e = sd["D"], sd["M"], sd["iv"], sd["k"], sd["e"]
    facets = [[sum(M[j][l] * D[i][l] for l in range(k)) for j in range(k)]
              for i in range(e)]
    x = strictly_feasible(facets)
    if x is None:
        return []
    H0 = _to_integer(x)
    amp = lambda Hh: all(iv(Hh, D[i]) > 0 for i in range(e))
    out = []
    for scale in (1, 2, 3, 5, 8, 13):
        for _ in range(40):
            H = [scale * v + rng.randint(-scale, scale) for v in H0]
            if not amp(H) or iv(c1, H) % 2 == 0:
                continue
            if H not in out:
                out.append(H)
            if len(out) >= nH:
                return out
    return out


def analyse(rays, H, c1, c2, md, md_max):
    import gkm_kx
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    from toric_cert import component_structure
    cur, bet, loci = md, {}, []
    while True:
        d = quiet(get_loci, rays, list(H), list(c1), c2, cur, verbose=False)
        loci = [en for L in d["layers"] for en in L["entries"]]
        if not loci:
            return dict(flag=None, verdict="camara vacia")
        P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
        bet = betti_dict(P_)
        if valid2(bet) or cur >= md_max:
            break
        cur += 1
    out = dict(md=cur, betti={str(x): y for x, y in bet.items()},
               b2=bet.get(2, 0), e=sum(bet.values()), valid=valid2(bet))
    if not out["valid"]:
        out.update(flag=None, verdict="P_t no valido (truncado?)")
        return out
    try:
        cs = quiet(component_structure, rays, list(H), loci)
        roles = [r.get("role") for r in cs["roles"]]
    except Exception:                                     # noqa: BLE001
        roles = [None] * len(loci)
    pts, npos = [], 0
    for en, role in zip(loci, roles):
        if role == "borde":
            continue
        if (en.get("n_zero") or 0) > 0:
            npos += 1
        w = []
        for kk, m in (en.get("ext1_weights") or {}).items():
            if m > 0:
                w.extend([tuple(int(x) for x in kk)] * m)
        pts.append(w)
    out["n_comp"] = len(pts)
    out["n_pos"] = npos
    ranks = sorted({weight_rank(w) for w in pts})
    out["ranks"] = ranks
    if max(ranks) < 2:
        out.update(flag="RANGO < 2: accion NO efectiva",
                   verdict="rango %s" % ranks)
        return out
    if npos:
        out.update(flag="componentes de dim > 0",
                   verdict="%d componentes positivas" % npos)
        return out
    fps = [gkm_kx.FixedPoint("p%d" % i, w) for i, w in enumerate(pts)]
    if not gkm_kx.check_pairwise_independent(fps)[0]:
        out.update(flag="pesos dependientes (sin grafo)",
                   verdict="pesos dependientes")
        return out
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    if not res["unique"]:
        out.update(flag="grafo GKM no unico", verdict="grafo no unico")
        return out
    n = len(pts)
    deg = collections.Counter()
    for ed in res["edges"]:
        for v in ed["pair"]:
            deg[v] += 1
    if len(res["edges"]) != n or any(deg[v] != 2 for v in range(n)):
        out.update(flag="grafo no ciclico", verdict="grafo no es un ciclo")
        return out
    out.update(flag=None, verdict="TORICA (b_2=%d)" % out["b2"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=5)
    ap.add_argument("--max-rays", type=int, default=8)
    ap.add_argument("--nH", type=int, default=4)
    ap.add_argument("--md", type=int, default=4)
    ap.add_argument("--md-max", type=int, default=6)
    ap.add_argument("--budget", type=float, default=450.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="hunt_nontoric_dim2.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data
    rng = random.Random(a.seed)

    cases, seen = [], set()
    for nm, rays in surfaces(a.min_rays, a.max_rays):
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
            if (5 + q) % 4:
                continue
            c2 = (5 + q) // 4
            key = (tuple(rr), tuple(c1), c2)
            if key in seen:
                continue
            seen.add(key)
            cases.append((nm, rr, list(c1), c2, sd))
    rng.shuffle(cases)
    print("dim M = 2, %d..%d rayos: %d ternas.  Marco rango<2, componentes "
          "positivas, grafo no ciclico, y b_2>=4."
          % (a.min_rays, a.max_rays, len(cases)))
    print("")

    rows, hits, t0 = [], [], time.time()
    for n, (nm, rays, c1, c2, sd) in enumerate(cases, 1):
        if time.time() - t0 > a.budget:
            print("  presupuesto agotado tras %d de %d ternas" % (n - 1,
                                                                  len(cases)))
            break
        for H in polarizations(sd, c1, a.nH, rng):
            r = analyse(rays, H, c1, c2, a.md, a.md_max)
            r.update(surface=nm, rays=[list(x) for x in rays], rho=sd["k"],
                     c1=c1, c2=c2, H=list(H))
            rows.append(r)
            big = (r.get("b2") or 0) >= 4
            if r.get("flag") or big:
                hits.append(r)
                print("  *** %-32s b_2=%-3s e=%-3s comp=%-3s rangos=%-7s "
                      "%s c1=%s c2=%s H=%s%s"
                      % (r.get("flag") or "b_2 grande", r.get("b2"),
                         r.get("e"), r.get("n_comp"), str(r.get("ranks")),
                         nm, c1, c2, H,
                         "   <<<<<< b_2>=4" if big else ""), flush=True)
        if n % 10 == 0:
            print("  [%d/%d ternas | %d camaras | %.0f s] marcadas=%d"
                  % (n, len(cases), len(rows), time.time() - t0, len(hits)),
                  flush=True)
    json.dump(rows, io.open(os.path.join(HERE, a.out), "w", encoding="utf-8"),
              indent=1)

    print("")
    print("=" * 74)
    print("%d camaras evaluadas, %d marcadas" % (len(rows), len(hits)))
    print("")
    print("  b_2 observado -> camaras")
    for b, c in sorted(collections.Counter(r.get("b2") for r in rows
                                           if r.get("b2") is not None).items()):
        print("    b_2=%-4s %4d%s" % (b, c, "   <<< b_2>=4" if b >= 4 else ""))
    print("")
    print("  veredictos")
    for v, c in collections.Counter(r.get("verdict") for r in rows
                                    ).most_common(12):
        print("    %-44s %4d" % (str(v)[:44], c))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
