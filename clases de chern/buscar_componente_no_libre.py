"""
buscar_componente_no_libre.py -- componentes fijas que NO contienen ninguna
gavilla localmente libre.

QUE SE BUSCA.  En rango 2 sobre una superficie lisa, reflexiva = localmente
libre, asi que una gavilla es localmente libre exactamente cuando
d := c_2(E^vv / E) = 0.  Una componente conexa del locus fijo cuyo estrato
GENERICO vive en una capa d > 0 no contiene, por tanto, ninguna gavilla
localmente libre: toda ella consiste en gavillas con singularidades.

POR QUE EXISTEN, Y POR QUE EN P^2 SON INEVITABLES.  La dimension de una
componente es

    n_0  =  max(b - 3, 0)  +  n_free ,

con b el numero de bloques (puntos del poligono) y n_free las direcciones
libres que aporta la TORSION.  El primer sumando solo puede ser positivo si
hay al menos 4 bloques, o sea al menos 4 rayos activos.  En P^2 hay solo 3
rayos, luego b <= 3 SIEMPRE y el primer sumando es cero: toda componente
positivo-dimensional de P^2 tiene n_0 = n_free > 0, y la torsion obliga a
d > 0.  Es decir:

    en P^2, TODA componente fija de dimension positiva carece por completo
    de gavillas localmente libres.

No es un accidente numerico sino una consecuencia de que rho = 1 no deja
sitio para un poligono.

    python buscar_componente_no_libre.py
    python buscar_componente_no_libre.py --max-rays 6 --budget 600
"""
import argparse
import collections
import io
import itertools
import json
import os
import random
import sys
import time
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def amples(sd, c1, n, rng):
    from exact_chambers import _to_integer, strictly_feasible
    D, M, iv, k, e = sd["D"], sd["M"], sd["iv"], sd["k"], sd["e"]
    fac = [[sum(M[j][l] * D[i][l] for l in range(k)) for j in range(k)]
           for i in range(e)]
    x = strictly_feasible(fac)
    if x is None:
        return []
    H0 = _to_integer(x)
    out = []
    for sc in (1, 2, 3, 5, 8):
        for _ in range(40):
            H = [sc * v + rng.randint(-sc, sc) for v in H0]
            if not all(iv(H, D[i]) > 0 for i in range(e)):
                continue
            if iv(c1, H) % 2 == 0:
                continue
            if H not in out:
                out.append(H)
            if len(out) >= n:
                return out
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=5)
    ap.add_argument("--max-c2", type=int, default=6)
    ap.add_argument("--md", type=int, default=4)
    ap.add_argument("--budget", type=float, default=420.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="componente_no_libre.json")
    a = ap.parse_args()

    from betti_bb import HD_of, assemble_entries
    from hunt_b5_nfree import surfaces
    from loci_cache import get_loci
    from toric_cert import surface_data
    rng = random.Random(a.seed)

    print("Componentes fijas SIN ninguna gavilla localmente libre")
    print("(estrato generico en una capa d > 0; en rango 2, d = 0 <=> "
          "localmente libre)")
    print("")

    cases = []
    for nm, rays in surfaces(a.min_rays, a.max_rays):
        try:
            sd = quiet(surface_data, rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        for c1 in itertools.product((0, 1), repeat=k):
            if not any(c1):
                continue
            q = iv(list(c1), list(c1))
            for c2 in range(0, a.max_c2 + 1):
                dim = 4 * c2 - q - 3
                if dim < 1:
                    continue
                cases.append((nm, [tuple(x) for x in rays], list(c1), c2,
                              dim, sd))
    cases.sort(key=lambda z: (z[5]["k"], z[4], z[3]))   # rho, dim, c2
    print("%d ternas (X,c1,c2), ordenadas por rho, luego dim M, luego c2"
          % len(cases))
    print("")

    hits, t0 = [], time.time()
    for idx, (nm, rays, c1, c2, dim, sd) in enumerate(cases, 1):
        if time.time() - t0 > a.budget:
            print("  presupuesto agotado tras %d de %d" % (idx - 1,
                                                           len(cases)))
            break
        for H in amples(sd, c1, 2, rng):
            try:
                d = quiet(get_loci, rays, list(H), list(c1), c2, a.md,
                          verbose=False)
            except Exception:                             # noqa: BLE001
                continue
            # etiquetar cada entrada con la capa d a la que pertenece:
            # assemble_entries lee ent["_d"], que nadie rellena por defecto
            loci = []
            for L in d["layers"]:
                for en in L["entries"]:
                    en["_d"] = L.get("d", 0)
                    loci.append(en)
            if not loci:
                continue
            try:
                _P, comps, _iso, _sk = assemble_entries(loci, HD_of(rays, H))
            except Exception:                             # noqa: BLE001
                continue
            for (dd, npl, nz, nb, w, how, pat) in comps:
                if nz <= 0:
                    continue
                layer = dd if dd is not None else 0
                if layer <= 0:
                    continue
                r = dict(surface=nm, rho=sd["k"], rays=[list(x) for x in rays],
                         c1=c1, c2=c2, dimM=dim, H=list(H), d=layer,
                         dim_comp=nz, b=nb, w=list(w), n_plus=npl)
                hits.append(r)
            if hits:
                break
        if hits and len(hits) >= 1 and idx % 1 == 0:
            pass
        if idx % 20 == 0:
            print("  [%d/%d | %.0f s]  encontradas %d"
                  % (idx, len(cases), time.time() - t0, len(hits)),
                  flush=True)

    json.dump(hits, io.open(os.path.join(HERE, a.out), "w", encoding="utf-8"),
              indent=1)
    print("")
    print("=" * 74)
    print("%d componentes SIN gavilla localmente libre" % len(hits))
    if hits:
        hits.sort(key=lambda r: (r["rho"], r["dimM"], r["c2"], r["dim_comp"]))
        print("")
        print("  LA MAS PEQUENA:")
        r = hits[0]
        print("    X = %s   rho = %d   rayos = %s"
              % (r["surface"], r["rho"], r["rays"]))
        print("    c1 = %s   c2 = %d   dim M = %d   H = %s"
              % (r["c1"], r["c2"], r["dimM"], r["H"]))
        print("    componente: dim %d,  b = %d bloques,  capa d = %d"
              % (r["dim_comp"], r["b"], r["d"]))
        print("")
        print("  por superficie:")
        for (s, rho), c in sorted(collections.Counter(
                (h["surface"], h["rho"]) for h in hits).items(),
                key=lambda z: z[0][1]):
            print("    %-14s rho=%d   %4d componentes" % (s, rho, c))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
