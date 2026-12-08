"""
scan_lambda_all.py -- pasa TODAS las familias indeterminadas por el filtro
lambda(u) y, para las que quedan decididas, reporta los invariantes.

Entrada: gkm_final_blowups.json (casos donde cámaras + simetrías no deciden).
Para cada familia (abanico, c1, c2) distinta:

  1. filtro lambda(u) con diferencias gauge-invariantes [test_lambda_prune]
  2. si sobrevive UNA completion:
       Fano     todas las K.C < 0
       indice   gcd de |K.C| sobre las aristas (las curvas invariantes generan
                H_2 en una variedad GKM)
       volumen  (-K)^dim por Atiyah-Bott -- NO depende del grafo
       rho      b_2 de la descomposición BB

    python scan_lambda_all.py
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from itertools import combinations
from math import gcd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from gkm_general_edges import multiple_of
from lambda_bundles import chi_T, first_moment, sheaf_m_dicts
from test_lambda_prune import fixed_points, gauge_invariant_weights


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def analyse(rays, H, c1, c2, max_delta=3):
    pts, d = fixed_points(rays, H, c1, c2, max_delta)
    fps = [gkm_kx.FixedPoint(p["name"], p["weights"]) for p in pts]
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    comps = res["completions"]
    dim = d["exp_dim"]

    e = len(rays)
    twists = [("O", [0] * e)]
    for s in (1, -1):
        for i in range(e):
            twists.append((f"O({'-' if s < 0 else ''}D{i})",
                           [s if j == i else 0 for j in range(e)]))
    mu, chi_u = gauge_invariant_weights(rays, pts, twists)
    groups = {}
    for nm, _ in twists:
        if chi_u[nm] is not None:
            groups.setdefault(chi_u[nm], []).append(nm)
    pairs = [(a, b) for g in groups.values() for a, b in combinations(g, 2)]

    alive = []
    for n, c in enumerate(comps, 1):
        bad = False
        for ed in c["edges"]:
            i, j = ed["pair"]
            delta = tuple(int(x) for x in ed["chi"])
            for A, B in pairs:
                dif = tuple((mu[A][i][t] - mu[B][i][t])
                            - (mu[A][j][t] - mu[B][j][t]) for t in (0, 1))
                if multiple_of(dif, delta) is None:
                    bad = True
                    break
            if bad:
                break
        if not bad:
            alive.append(n)

    xi, xi2 = gkm_kx.default_general_weight(2), gkm_kx.alt_general_weight(2)
    vol, _ = gkm_kx.km_top_via_localization(fps, dim, [xi, xi2])
    poin = gkm_kx.bb_poincare(fps, xi)
    out = dict(dim=dim, n_fixed=len(pts), n_comp=len(comps), alive=alive,
               volume=str(vol), rho=poin.get(2, 0),
               betti={str(k): v for k, v in sorted(poin.items())},
               n_pairs=len(pairs))
    if len(alive) == 1:
        c = comps[alive[0] - 1]
        kcs = [int(e_["KC"]) for e_ in c["edges"]]
        idx = 0
        for k in kcs:
            idx = gcd(idx, abs(k))
        out.update(KC={str(x): y for x, y in c["KC_multiset"].items()},
                   fano=all(k < 0 for k in kcs), index=idx, n_edges=len(kcs))
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default="gkm_final_blowups.json",
                    help="salida de scan_gkm_final.py (casos que cámaras + "
                         "simetrías no deciden)")
    ap.add_argument("--out", default="lambda_all.json")
    ap.add_argument("--max-delta", type=int, default=3)
    a = ap.parse_args()

    rows = [x for x in json.load(open(a.inp))
            if x.get("distinct_KC", 0) > 1]
    fams = {}
    for x in rows:
        fams.setdefault((tuple(map(tuple, x["rays"])), tuple(x["c1"]), x["c2"]), x)
    print(f"{len(fams)} familias indeterminadas (de {len(rows)} cámaras)\n")

    out, t0 = [], time.time()
    for n, ((rays, c1, c2), x) in enumerate(fams.items(), 1):
        print(f"[{n}/{len(fams)}] rayos={list(rays)} c1={list(c1)} c2={c2} "
              f"H={x['H']} ...", flush=True)
        try:
            r = analyse(list(rays), x["H"], list(c1), c2, a.max_delta)
        except Exception as exc:                         # noqa: BLE001
            print(f"    ERROR {exc}")
            continue
        r.update(rays=[list(v) for v in rays], c1=list(c1), c2=c2, H=x["H"])
        out.append(r)
        if len(r["alive"]) == 1:
            print(f"    DECIDIDO  dim={r['dim']} rho={r['rho']} "
                  f"indice={r['index']} vol={r['volume']} Fano={r['fano']} "
                  f"K.C={r['KC']}  ({time.time()-t0:.0f}s)", flush=True)
        else:
            print(f"    sin decidir: sobreviven {r['alive']} de {r['n_comp']}"
                  f"  ({time.time()-t0:.0f}s)", flush=True)

    json.dump(out, open(a.out, "w"), indent=1)
    dec = [r for r in out if len(r["alive"]) == 1]
    print(f"\n{'='*92}")
    print(f"  {len(out)} familias | DECIDIDAS por lambda: {len(dec)}")
    print(f"\n  {'superficie (rayos)':46s} {'c1':12s} {'c2':>2s} {'dim':>3s} "
          f"{'rho':>3s} {'idx':>3s} {'vol':>6s}  Fano")
    for r in dec:
        lbl = ",".join(f"({a},{b})" for a, b in r["rays"])
        print(f"  {lbl:46s} {str(r['c1']):12s} {r['c2']:2d} {r['dim']:3d} "
              f"{r['rho']:3d} {r['index']:3d} {r['volume']:>6s}  {r['fano']}")
    vols = sorted({r["volume"] for r in dec})
    print(f"\n  volúmenes distintos: {vols}")
    print(f"  escrito {a.out}")


if __name__ == "__main__":
    main()
