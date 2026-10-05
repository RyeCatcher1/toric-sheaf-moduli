"""
search_gkm_fano_dim3.py -- find INTERESTING dimension-3 GKM Fano moduli.

dim M = 4 c2 - c1^2 - 3 = 3   <=>   c1^2 = 4 c2 - 6   (so c1^2 = 2 mod 4).

The generic sweep only ever turned up rho=1, index=4, volume=64 -- i.e. P^3,
which is not interesting.  This script widens the surface list (all smooth
complete toric surfaces obtained from P2 / F_a by up to `--blowups` point
blowups) and every ample H in a box, restricted to dim 3, and ranks hits by
how far they are from P^3.

"Interesting" = GKM + Fano + NOT (rho == 1 and index == 4), i.e. anything
whose Picard rank or Fano index differs from projective space.

Reuses search_gkm_fano.analyse (GKM checks, edges, K.C, index = gcd{-K.C},
volume = (-K)^3 by Atiyah-Bott at two very general xi) and
hunt_b5_nfree.surfaces (the blowup generator).

    python search_gkm_fano_dim3.py --blowups 2 --budget 600
"""
import argparse, io, json, os, sys, time
from contextlib import redirect_stdout
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from search_gkm_fano import analyse
from hunt_b5_nfree import surfaces
from betti_general import build_fan_from_rays


def dim3_cases(min_rays, max_rays, hbox, per_surface_H):
    for sname, rays in surfaces(min_rays, max_rays):
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(x, y):
            return sum(x[p] * y[q] * int_matrix[p][q]
                       for p in range(k) for q in range(k))

        def hw(H):
            return [iv(H, D_in_basis[i]) for i in range(len(rays))]

        amples = [list(H) for H in product(range(0, hbox + 1), repeat=k)
                  if any(H) and all(x > 0 for x in hw(list(H)))]
        amples.sort(key=lambda H: (sum(H), H))
        amples = amples[:per_surface_H]
        if not amples:
            continue

        for c1 in product((0, 1), repeat=k):
            c1 = list(c1)
            c1sq = iv(c1, c1)
            if (c1sq + 6) % 4:                 # need c2 = (c1^2+6)/4 integral
                continue
            c2 = (c1sq + 6) // 4
            for H in amples:
                if iv(c1, H) % 2 == 0:         # need c1.H odd
                    continue
                yield sname, rays, H, c1, c2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-rays", type=int, default=3)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--hbox", type=int, default=3)
    ap.add_argument("--per-surface-H", type=int, default=4)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--budget", type=float, default=600)
    ap.add_argument("--max-cases", type=int, default=400)
    ap.add_argument("--out", default="gkm_fano_dim3.json")
    a = ap.parse_args()

    todo = list(dim3_cases(a.min_rays, a.max_rays, a.hbox, a.per_surface_H))
    # cheapest first: fewer rays, then smaller c2.  The blowup generator emits
    # P2+3 (6 rays) before it ever reaches F0, so without this the budget is
    # spent entirely on the most expensive surfaces.
    todo.sort(key=lambda t: (len(t[1]), t[4], sum(t[2])))
    todo = todo[:a.max_cases]
    print(f"{len(todo)} candidate dim-3 cases "
          f"({a.min_rays}-{a.max_rays} rays)\n")

    rows, t0, hits = [], time.time(), []
    for i, (sname, rays, H, c1, c2) in enumerate(todo, 1):
        if time.time() - t0 > a.budget:
            print(f"\n[budget reached after {i-1} cases]")
            break
        try:
            r = analyse(rays, H, c1, c2, 3, a.max_delta)
        except Exception as exc:                      # noqa: BLE001
            r = dict(status=f"error: {exc}")
        r.update(surface=sname, rays=[list(x) for x in rays], H=H, c1=c1,
                 c2=c2, dim=3)
        rows.append(r)
        if r.get("fano"):
            interesting = not (r["rho"] == 1 and r["index"] == 4)
            r["interesting"] = interesting
            mark = "***" if interesting else "   "
            print(f"{mark} [{i}] {sname} rays={len(rays)} H={H} c1={c1} c2={c2}"
                  f"  rho={r['rho']} index={r['index']} vol={r['volume']}"
                  f"  #fix={r['n_fixed']}"
                  + ("   <- NOT P^3" if interesting else "   (= P^3)"),
                  flush=True)
            if interesting:
                hits.append(r)

    json.dump(rows, open(a.out, "w"), indent=1)
    fano = [r for r in rows if r.get("fano")]
    print(f"\n{'='*86}")
    print(f"  {len(rows)} cases in {time.time()-t0:.0f}s | "
          f"GKM {sum(1 for r in rows if r['status']=='ok')} | "
          f"Fano {len(fano)} | INTERESTING (not P^3) {len(hits)}")
    if hits:
        print(f"\n  {'case':52s} {'rho':>3s} {'idx':>3s} {'vol':>8s} {'#fix':>5s}  Betti")
        for r in hits:
            lbl = f"{r['surface']} rays={len(r['rays'])} H={r['H']} c1={r['c1']} c2={r['c2']}"
            bet = " ".join(f"{v}" for _, v in sorted(r['betti'].items(),
                                                     key=lambda t: int(t[0])))
            print(f"  {lbl:52s} {r['rho']:3d} {r['index']:3d} "
                  f"{str(r['volume']):>8s} {r['n_fixed']:5d}  [{bet}]")
    print(f"\n  wrote {a.out}")


if __name__ == "__main__":
    main()
