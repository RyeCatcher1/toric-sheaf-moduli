"""Scan b_0 of M_H(2,c1,c2) over the non-Walter region of every toric surface
found by walter_polygons (minimal resolutions of lattice polygons with
width > perimeter in every ruling direction).

  python scan_nonwalter.py --R 9 --nmax 20 --samples 25 --Delta 4-10 --full 3
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import argparse, itertools, json, sys, time
from multiprocessing import Pool
import numpy as np
from walter_polygons import analyse, det, convex_hull, selfint_from_rays
from walter_margin import margin
from rigid_walls import (Surface, canonical, sample_ells, b0_rigid, anchors_for,
                         poincare_M)


def nonwalter_surfaces(R, nmax, quads_r=5):
    cands = [[(0, 0), (a, b), (c, d)]
             for a, b, c, d in itertools.product(range(-R, R + 1), repeat=4)
             if det((a, b), (c, d)) > 0]
    for pts in itertools.combinations(list(itertools.product(range(-quads_r, quads_r + 1), repeat=2)), 4):
        if (0, 0) in pts:
            h = convex_hull(pts)
            if len(h) == 4:
                cands.append(h)
    found = {}
    for V in cands:
        per, rays, pairs, slack = analyse(V)
        if slack is None or slack <= 0 or len(rays) > nmax:
            continue
        key = canonical(selfint_from_rays(rays))
        found.setdefault(key, V)
    return found


def scan_one(args):
    s, samples, Deltas, nfull_max, seed = args
    rng = np.random.default_rng(seed)
    S = Surface(s)
    m, _ = margin(S)
    ells = sample_ells(S, samples, True, rng)
    hist = {}; hits = []; anomalies = []; fullchecks = []
    for ell in ells:
        assert not S.walter_holds(ell)
        for Delta in Deltas:
            res = b0_rigid(S, ell, Delta)
            for eps, per in res.items():
                if per is None:
                    continue
                anch = anchors_for(S, eps)
                if not anch:
                    continue
                vs = {per.get(fi, 0) for fi in anch}
                if len(vs) > 1 or min(vs) < 0:
                    anomalies.append(dict(fan=s, ell=ell.tolist(), Delta=Delta, eps=eps,
                                          vals={fi: per.get(fi, 0) for fi in anch}))
                    continue
                b0 = vs.pop()
                hist[b0] = hist.get(b0, 0) + 1
                if b0 >= 2:
                    hits.append(dict(fan=s, rays=S.rays, ell=ell.tolist(),
                                     H=S.H_class(ell).tolist(), Delta=Delta,
                                     eps=list(eps), b0=b0))
    # full Poincaré checks spread over Delta, generic H only
    for Delta in Deltas:
        if Delta > 9 or not ells:
            continue
        done = 0
        for ell in ells:
            for eps, per in b0_rigid(S, ell, Delta).items():
                anch = anchors_for(S, eps) if per else []
                if not anch or done >= nfull_max:
                    continue
                out = [poincare_M(S, ell, eps, Delta, S.fibrations[fi][1]) for fi in anch]
                if any(o[2] for o in out):
                    continue  # H on a non-rigid wall of this parity
                Ps = {tuple(o[0]) for o in out}
                P = list(out[0][0])
                ok = (len(Ps) == 1 and P[0] == per.get(anch[0], 0) and min(P) >= 0
                      and P == P[::-1] and len(P) - 1 == Delta - 3)
                fullchecks.append(dict(fan=s, Delta=Delta, eps=eps, P=P, ok=ok))
                done += 1
            if done >= nfull_max:
                break
    return dict(n=len(s), fan=s, margin=m, samples=len(ells), b0_hist=hist,
                hits=hits, anomalies=anomalies, fullchecks=fullchecks)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--R", type=int, default=9)
    ap.add_argument("--nmax", type=int, default=20)
    ap.add_argument("--samples", type=int, default=10)
    ap.add_argument("--Delta", default="4-10")
    ap.add_argument("--full", type=int, default=2, help="full Poincaré checks per Delta")
    ap.add_argument("--extra", default="", help="extra fans: self-int sequences sep. by ';'")
    ap.add_argument("--procs", type=int, default=14)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="scan_nonwalter.json")
    a = ap.parse_args()
    lo, hi = map(int, a.Delta.split("-")); Deltas = list(range(lo, hi + 1))
    surfs = set(nonwalter_surfaces(a.R, a.nmax))
    for t in filter(None, a.extra.split(";")):
        surfs.add(canonical(tuple(int(x) for x in t.split(","))))
    order = sorted(surfs, key=lambda s: (len(s), s))
    print(f"{len(order)} non-Walter surfaces with n <= {a.nmax}", flush=True)
    jobs = [(s, a.samples, Deltas, a.full, a.seed + i) for i, s in enumerate(order)]
    results = []
    t0 = time.time()
    with Pool(a.procs) as pool:
        for r in pool.imap_unordered(scan_one, jobs):
            results.append(r)
            bad = sum(not c["ok"] for c in r["fullchecks"])
            print(f"[{len(results)}/{len(order)}] n={r['n']} s*={r['margin']:+.3f} "
                  f"samples={r['samples']} b0={dict(sorted(r['b0_hist'].items()))} "
                  f"hits={len(r['hits'])} anomalies={len(r['anomalies'])} "
                  f"full={len(r['fullchecks'])}/bad={bad} {time.time()-t0:.0f}s", flush=True)
    json.dump(results, open(a.out, "w"), indent=1, default=str)
    H = sum(len(r["hits"]) for r in results); A = sum(len(r["anomalies"]) for r in results)
    F = sum(len(r["fullchecks"]) for r in results)
    FB = sum(not c["ok"] for r in results for c in r["fullchecks"])
    C = sum(sum(r["b0_hist"].values()) for r in results)
    print(f"\nDONE surfaces={len(results)} cases={C} hits={H} anomalies={A} "
          f"fullchecks={F} bad={FB}", flush=True)


if __name__ == "__main__":
    main()
