"""
search_e6_b2_poscomp.py -- busca moduli de dim 3 con los MISMOS e y b_2 que
P(T_{P^2}), o sea  P_t = 1 + 2t^2 + 2t^4 + t^6  (e = 6, b_2 = 2),
PERMITIENDO que el locus fijo tenga componentes de dimension positiva, que se
suponen P^1  (n_0 = 1, el polygon space con b = 4 es Mbar_{0,4} = P^1).

ES EL BARRIDO MAS BARATO POSIBLE.  e y b_2 salen del ENSAMBLAJE BB y nada mas:
no hace falta localizacion (que falla con pesos tangentes nulos), ni grafo GKM
(que no esta definido ahi), ni el test de raices.  Por eso este barrido SI
puede cribar los casos con n_0 > 0, que los anteriores dejaban indeterminados.

LA COMBINATORIA.  Cada punto aislado aporta t^{2 n_+} y cada P^1 aporta
t^{2 n_+} (1 + t^2), y  e = #aislados + 2 #P^1.  Para llegar a
1 + 2t^2 + 2t^4 + t^6  con al menos una P^1 hay tres patrones:

    4 aislados + 1 P^1 ,    2 aislados + 2 P^1 ,    0 aislados + 3 P^1 .

El tercero es exacto con indices BB n_+ = 0, 1, 2:
    (1+t^2) + t^2(1+t^2) + t^4(1+t^2) = 1 + 2t^2 + 2t^4 + t^6 .

VALIDEZ.  Se exige b_0 = 1, P_t palindromico y e par; si falla, la enumeracion
esta truncada y se sube max_delta.

    python search_e6_b2_poscomp.py --min-rays 4 --max-rays 6
    python search_e6_b2_poscomp.py --min-rays 7 --max-rays 7 --jobs 2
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

TARGET = {0: 1, 2: 2, 4: 2, 6: 1}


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


def betti_and_structure(rays, H, c1, c2, md):
    """(betti, n_aislados, [n_plus de las componentes con n_0>0], n_loci)."""
    from betti_bb import HD_of, assemble_entries, betti_dict
    from loci_cache import get_loci
    d = quiet(get_loci, rays, list(H), list(c1), c2, md, verbose=False)
    loci = [en for L in d["layers"] for en in L["entries"]]
    if not loci:
        return {}, 0, [], 0
    P_, _c, _i, _s = assemble_entries(loci, HD_of(rays, H))
    bet = betti_dict(P_)
    iso = sum(1 for en in loci if en.get("n_zero", 0) == 0)
    pos = [(en.get("n_zero"), en.get("n_plus"))
           for en in loci if en.get("n_zero", 0) > 0]
    return bet, iso, pos, len(loci)


def work(job):
    name, rays, c1, c2, md, md_max = job
    from toric_cert import ample_odd_Hs, surface_data
    try:
        sd = surface_data(rays)
        Hs = quiet(ample_odd_Hs, sd, c1, want=1, limit=10)
    except Exception as ex:                               # noqa: BLE001
        return dict(surface=name, c1=c1, c2=c2, skip="error: %s"
                    % type(ex).__name__)
    if not Hs:
        return dict(surface=name, c1=c1, c2=c2, skip="sin H amplio impar")
    H = Hs[0]
    cur = md
    bet, iso, pos, n = betti_and_structure(rays, H, c1, c2, cur)
    while cur < md_max and n and not valid(bet):
        cur += 1
        bet, iso, pos, n = betti_and_structure(rays, H, c1, c2, cur)
    return dict(surface=name, rays=[list(r) for r in rays], c1=c1, c2=c2,
                H=list(H), md=cur, n_loci=n, n_iso=iso,
                poscomp=[list(p) for p in pos],
                betti={str(k): v for k, v in bet.items()},
                e=sum(bet.values()) if bet else None,
                valid=valid(bet) if n else True,
                is_target=(bet == TARGET))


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
    ap.add_argument("--out", default="search_e6_b2_poscomp.json")
    a = ap.parse_args()
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:                                     # noqa: BLE001
        pass

    cs = cases(a.min_rays, a.max_rays)
    jobs = [(n, r, c1, c2, a.md, a.md_max) for n, r, c1, c2 in cs]
    print("objetivo  P_t = 1 + 2t^2 + 2t^4 + t^6   (e = 6, b_2 = 2, dim 3)")
    print("permitiendo componentes fijas de dimension positiva (P^1)")
    print("%d casos (%d..%d rayos), md=%d..%d, %d procesos"
          % (len(jobs), a.min_rays, a.max_rays, a.md, a.md_max, a.jobs))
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
            if rec.get("is_target"):
                hits.append(rec)
                np_ = rec["poscomp"]
                print("  *** Betti (1,2,2,1) ***  %-10s c1=%-18s c2=%-3s "
                      "aislados=%-3s  P^1=%-3s %s%s"
                      % (rec["surface"], str(rec["c1"]), rec["c2"],
                         rec["n_iso"], len(np_),
                         "(n_0,n_+)=%s" % np_ if np_ else "",
                         "   <<<<<< CON COMPONENTES POSITIVAS" if np_ else ""),
                      flush=True)
            if done % 40 == 0:
                print("  [%d/%d] %.0f s  objetivo=%d"
                      % (done, len(jobs), time.time() - t0, len(hits)),
                      flush=True)
                with io.open(os.path.join(HERE, a.out), "w",
                             encoding="utf-8") as f:
                    json.dump(rows, f, indent=1)
            if time.time() - t0 > a.budget:
                print("  presupuesto agotado tras %d casos" % done)
                break
    with io.open(os.path.join(HERE, a.out), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1)

    ok = [r for r in rows if r.get("valid") and r.get("betti")]
    wpos = [r for r in rows if r.get("is_target") and r.get("poscomp")]
    print("")
    print("=" * 74)
    print("evaluados %d de %d   (workers muertos: %d)"
          % (len(rows), len(jobs), dead))
    print("con Betti validos            : %d" % len(ok))
    print("con Betti (1,2,2,1)          : %d" % len(hits))
    print("de esos, CON componentes P^1 : %d" % len(wpos))
    for r in wpos:
        print("    %-10s rayos=%s" % (r["surface"], r["rays"]))
        print("        c1=%s c2=%s H=%s md=%s  aislados=%s  (n_0,n_+)=%s"
              % (r["c1"], r["c2"], r["H"], r["md"], r["n_iso"], r["poscomp"]))
    print("")
    print("-> %s" % os.path.join(HERE, a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
