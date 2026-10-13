"""
search_4iso_1curve.py -- busca moduli de dim 3 cuyo locus fijo sea
exactamente  4 PUNTOS AISLADOS + 1 CURVA (una componente con n_0 = 1, o sea
P^1 = Mbar_{0,4}, el polygon space con b = 4).

POR QUE ESE PATRON.  Con e = #aislados + 2 #P^1 = 6 y
P_t = 1 + 2t^2 + 2t^4 + t^6 (los mismos e y b_2 que P(T_{P^2})), los patrones
con alguna componente positiva son 4+1, 2+2 y 0+3.  La fuente y el sumidero de
la descomposicion BB son unicos, lo que restringe los otros dos, asi que 4+1 es
el candidato natural.

SE CUENTAN COMPONENTES CONEXAS, NO ESTRATOS.  La enumeracion de Klyachko da
ESTRATOS: los de borde de una componente positiva tambien tienen n_0 = 0 y
contarlos como puntos aislados sobrecuenta.  Se usa
toric_cert.component_structure, que separa el estrato generico de cada
componente (regla  max(b-3,0) + n_free = n_0) de sus bordes.

No hace falta localizacion ni grafo GKM: el patron y los Betti salen del
ensamblaje BB.  Por eso este barrido SI ve los casos con n_0 > 0.

    python search_4iso_1curve.py --min-rays 4 --max-rays 6
    python search_4iso_1curve.py --min-rays 7 --max-rays 7 --jobs 2
    python search_4iso_1curve.py --any-pattern     # lista todos los patrones
"""
import argparse
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.join(HERE, "calculo_numeros_de_betti")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

TARGET_BETTI = {0: 1, 2: 2, 4: 2, 6: 1}


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def valid(bet):
    if not bet:
        return False
    top = max(bet)
    return (bet.get(0, 0) == 1
            and all(bet.get(k, 0) == bet.get(top - k, 0) for k in bet)
            and sum(bet.values()) % 2 == 0)


def analyse(rays, H, c1, c2, md):
    """(betti, n_aislados, [(n_0,n_+) por componente positiva], n_estratos)."""
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    from toric_cert import component_structure
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return {}, 0, [], 0
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    bet = betti_dict(P_)
    try:
        cs = quiet(component_structure, rays, list(H), loci)
    except Exception:                                     # noqa: BLE001
        # sin estructura: al menos no mezclar bordes con puntos
        iso = sum(1 for en in loci if en.get("n_zero", 0) == 0)
        pos = [(en.get("n_zero"), en.get("n_plus"))
               for en in loci if en.get("n_zero", 0) > 0]
        return bet, iso, pos, len(loci)
    iso, pos = 0, []
    for en, r in zip(loci, cs["roles"]):
        role = r.get("role")
        if role == "punto":
            iso += 1
        elif role == "generico":
            pos.append((en.get("n_zero"), en.get("n_plus")))
    return bet, iso, pos, len(loci)


def work(job):
    name, rays, c1, c2, md, md_max = job
    from toric_cert import ample_odd_Hs, surface_data
    try:
        sd = surface_data(rays)
        Hs = quiet(ample_odd_Hs, sd, c1, want=1, limit=10)
    except Exception as ex:                               # noqa: BLE001
        return dict(surface=name, c1=c1, c2=c2, skip=type(ex).__name__)
    if not Hs:
        return dict(surface=name, c1=c1, c2=c2, skip="sin H amplio impar")
    H = Hs[0]
    cur = md
    bet, iso, pos, n = analyse(rays, H, c1, c2, cur)
    while cur < md_max and n and not valid(bet):
        cur += 1
        bet, iso, pos, n = analyse(rays, H, c1, c2, cur)
    curves = [p for p in pos if p[0] == 1]
    return dict(surface=name, rays=[list(r) for r in rays], c1=c1, c2=c2,
                H=list(H), md=cur, n_strata=n, n_iso=iso,
                poscomp=[list(p) for p in pos],
                n_curves=len(curves),
                betti={str(k): v for k, v in bet.items()},
                e=sum(bet.values()) if bet else None,
                valid=valid(bet) if n else True,
                pattern="%d aisl + %d pos" % (iso, len(pos)),
                is_4_1=(iso == 4 and len(pos) == 1 and len(curves) == 1),
                betti_ok=(bet == TARGET_BETTI))


def cases(min_rays, max_rays):
    from hunt_b5_nfree import surfaces
    from toric_cert import surface_data
    out, seen = [], set()
    for name, rays in surfaces(min_rays, max_rays):
        try:
            sd = surface_data(rays)
        except Exception:                                 # noqa: BLE001
            continue
        k, iv = sd["k"], sd["iv"]
        for c1 in product((0, 1), repeat=k):
            if not any(c1):
                continue
            c1sq = iv(list(c1), list(c1))
            if (6 + c1sq) % 4:
                continue
            key = (tuple(map(tuple, rays)), tuple(c1))
            if key in seen:
                continue
            seen.add(key)
            out.append((name, [tuple(r) for r in rays], list(c1),
                        (6 + c1sq) // 4))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=4)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--md", type=int, default=4)
    ap.add_argument("--md-max", type=int, default=7)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--budget", type=float, default=1800.0)
    ap.add_argument("--any-pattern", action="store_true")
    ap.add_argument("--out", default="search_4iso_1curve.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    cs = cases(a.min_rays, a.max_rays)
    jobs = [(n, r, c1, c2, a.md, a.md_max) for n, r, c1, c2 in cs]
    print("objetivo: locus fijo = 4 puntos aislados + 1 curva (n_0 = 1)")
    print("          en dim M = 3; se mira ademas si P_t = 1+2t^2+2t^4+t^6")
    print("%d casos (%d..%d rayos), %d procesos" % (len(jobs), a.min_rays,
                                                    a.max_rays, a.jobs))
    print("")
    rows, hits, dead, t0 = [], [], 0, time.time()
    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(work, j): j for j in jobs}
        done = 0
        for fu in as_completed(futs):
            done += 1
            try:
                rec = fu.result()
            except Exception:                             # noqa: BLE001
                dead += 1
                continue
            rows.append(rec)
            if rec.get("is_4_1"):
                hits.append(rec)
                print("  *** 4 AISLADOS + 1 CURVA ***  %-10s c1=%-18s c2=%-3s"
                      "  P_t=%s  e=%s  %s"
                      % (rec["surface"], str(rec["c1"]), rec["c2"],
                         rec["betti"], rec["e"],
                         "<<<<<< Y Betti = (1,2,2,1)" if rec["betti_ok"]
                         else ""), flush=True)
            if done % 60 == 0:
                print("  [%d/%d] %.0f s  patron 4+1 = %d"
                      % (done, len(jobs), time.time() - t0, len(hits)),
                      flush=True)
            if time.time() - t0 > a.budget:
                print("  presupuesto agotado tras %d casos" % done)
                break
    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)

    import collections
    print("")
    print("=" * 74)
    print("evaluados %d de %d  (workers muertos: %d)"
          % (len(rows), len(jobs), dead))
    ev = [r for r in rows if r.get("betti")]
    print("")
    print("  patron del locus fijo (componentes CONEXAS) -> casos")
    for k, v in collections.Counter(r.get("pattern") for r in ev).most_common(
            14):
        print("    %-24s %d" % (k, v))
    print("")
    print("  con alguna componente positiva: %d"
          % sum(1 for r in ev if r.get("poscomp")))
    print("  con el patron 4 aislados + 1 curva: %d" % len(hits))
    print("  de esos, con Betti (1,2,2,1): %d"
          % sum(1 for r in hits if r["betti_ok"]))
    for r in hits:
        print("    %-10s rayos=%s" % (r["surface"], r["rays"]))
        print("        c1=%s c2=%s H=%s md=%s  P_t=%s  (n_0,n_+)=%s"
              % (r["c1"], r["c2"], r["H"], r["md"], r["betti"], r["poscomp"]))
    if a.any_pattern:
        print("")
        print("  TODOS los casos con componente positiva:")
        for r in ev:
            if r.get("poscomp"):
                print("    %-10s c1=%-18s c2=%-3s %-16s P_t=%-30s e=%s"
                      % (r["surface"], str(r["c1"]), r["c2"], r["pattern"],
                         str(r["betti"]), r["e"]))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
