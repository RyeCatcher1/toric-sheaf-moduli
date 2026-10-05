"""
scan_gkm_unresolved.py -- is the chamber transfer always enough?

gkm-chamber-transfer proposition: for two ample H1, H2 with c1.Hi odd and
U = {stable for both}, a T-invariant curve of M_2 joining two fixed points of
U lies in U, hence is an edge of M_1 too, with the same weights and K.C.  By
symmetry the edges joining two SHARED fixed sheaves are the SAME SET in both
chambers.

So every other chamber B constrains an ambiguous chamber A:

    { edges of A among shared(A,B) }  ==  { edges of B among shared(A,B) }

If B is forced, its edge set is known.  If B is itself ambiguous, the true
graph of B is one of its completions, so the constraint is the disjunction:
A's completion must match the shared-restriction of SOME completion of B.
That is still a genuine constraint (and is what this script uses).

This searches for a case where SEVERAL completions survive ALL of these
constraints -- i.e. the fixed-point data plus every chamber of the same
(c1, c2) still fails to determine the GKM graph.

    python scan_gkm_unresolved.py --surfaces dP6 --max-dim 4 --budget 900
"""
import argparse
import io
import json
import os
import sys
import time
from contextlib import redirect_stdout
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from betti_general import build_fan_from_rays
from hunt_b5_nfree import surfaces as blowup_surfaces
from search_gkm_fano import SURFACES

BASE_SURFACES = dict(SURFACES)


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def chamber(rays, H, c1, c2, max_delta):
    """Fixed sheaves (intrinsic keys) + the edge sets of every completion."""
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    fps, keys = [], []
    for layer in d["layers"]:
        for idx, ent in enumerate(layer["entries"]):
            wts = []
            for w, mult in (ent.get("ext1_weights") or {}).items():
                if mult > 0:
                    wts.extend([tuple(int(x) for x in w)] * mult)
            fps.append(gkm_kx.FixedPoint(f"d{layer['d']}.{idx}", wts))
            keys.append((layer["d"], tuple(ent["A"]), tuple(ent["deltas"]),
                         str(ent["pattern"])))
    if not fps:
        return None
    if not gkm_kx.check_finitely_many_fixed_points(fps)[0]:
        return None
    if not gkm_kx.check_pairwise_independent(fps)[0]:
        return None
    res = quiet(gkm_kx.build_edges, fps, gkm_kx.default_general_weight(2))
    comps = res.get("completions") or []
    if not comps or res.get("too_many_completions"):
        return None
    edge_sets = [{frozenset((keys[i], keys[j]))
                  for (i, j) in (e["pair"] for e in c["edges"])} for c in comps]
    kcs = [tuple(sorted((str(k), v) for k, v in c["KC_multiset"].items()))
           for c in comps]
    return dict(keys=set(keys), edge_sets=edge_sets, kcs=kcs,
                n_fixed=len(fps), unique=bool(res["unique"]), dim=d["exp_dim"])


def survivors(A, others):
    """Completions of A compatible with every other chamber."""
    alive = list(range(len(A["edge_sets"])))
    used = 0
    for B in others:
        shared = A["keys"] & B["keys"]
        if len(shared) < 2:
            continue
        bsets = {frozenset(e for e in es if all(x in shared for x in e))
                 for es in B["edge_sets"]}
        if len(bsets) == 1 and not next(iter(bsets)):
            continue                      # no shared-to-shared edge: no info
        new = [n for n in alive
               if frozenset(e for e in A["edge_sets"][n]
                            if all(x in shared for x in e)) in bsets]
        if len(new) < len(alive):
            used += 1
        alive = new
        if len(alive) <= 1:
            break
    return alive, used


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default="dP6,dP7",
                    help="names from SURFACES, or 'blowups' for the generator")
    ap.add_argument("--min-rays", type=int, default=5)
    ap.add_argument("--max-rays", type=int, default=6)
    ap.add_argument("--max-dim", type=int, default=4)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--hbox", type=int, default=4)
    ap.add_argument("--budget", type=float, default=900)
    ap.add_argument("--out", default="gkm_unresolved.json")
    a = ap.parse_args()

    if a.surfaces == "blowups":
        surfs = blowup_surfaces(a.min_rays, a.max_rays)
    else:
        surfs = [(n, BASE_SURFACES[n]) for n in a.surfaces.split(",")
                 if n in BASE_SURFACES]
    print(f"{len(surfs)} surfaces, |H| box {a.hbox}, dim <= {a.max_dim}")

    t0, rows = time.time(), []
    for sname, rays in surfs:
        fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
        k = len(fan.pic_basis)

        def iv(x, y):
            return sum(x[p] * y[q] * int_matrix[p][q]
                       for p in range(k) for q in range(k))

        amples = [list(H) for H in product(range(0, a.hbox + 1), repeat=k)
                  if any(H) and all(iv(list(H), D_in_basis[i]) > 0
                                    for i in range(len(rays)))]
        for c1 in product((0, 1), repeat=k):
            c1 = list(c1)
            c1sq = iv(c1, c1)
            c2 = -(-c1sq // 4)
            while 4 * c2 - c1sq - 3 <= a.max_dim:
                dim = 4 * c2 - c1sq - 3
                if dim < 1:
                    c2 += 1
                    continue
                if time.time() - t0 > a.budget:
                    print("[budget reached]")
                    json.dump(rows, open(a.out, "w"), indent=1, default=str)
                    return
                Hs = [H for H in amples if iv(c1, H) % 2]
                chambers = []
                for H in Hs:
                    try:
                        C = chamber(rays, H, c1, c2, a.max_delta)
                    except Exception:                     # noqa: BLE001
                        C = None
                    if C:
                        C["H"] = H
                        chambers.append(C)
                amb = [C for C in chambers if not C["unique"]]
                if not amb:
                    c2 += 1
                    continue
                for A in amb:
                    alive, used = survivors(A, [B for B in chambers if B is not A])
                    kcs = {A["kcs"][n] for n in alive}
                    row = dict(surface=sname, rays=[list(r) for r in rays],
                               H=A["H"], c1=c1, c2=c2, dim=dim,
                               n_fixed=A["n_fixed"],
                               completions=len(A["edge_sets"]),
                               survivors=len(alive),
                               distinct_KC_before=len(set(A["kcs"])),
                               distinct_KC_after=len(kcs),
                               chambers_used=used,
                               n_chambers=len(chambers))
                    rows.append(row)
                    flag = ("UNRESOLVED" if len(kcs) > 1 else
                            ("resolved" if len(alive) == 1 else "ambiguous-but-same-KC"))
                    print(f"  {flag:22s} {sname} H={A['H']} c1={c1} c2={c2} "
                          f"dim={dim} #fix={A['n_fixed']} "
                          f"completions={len(A['edge_sets'])} -> {len(alive)} "
                          f"| distinct K.C {len(set(A['kcs']))} -> {len(kcs)} "
                          f"| chambers {len(chambers)} (informative {used})",
                          flush=True)
                c2 += 1

    json.dump(rows, open(a.out, "w"), indent=1, default=str)
    hard = [r for r in rows if r["distinct_KC_after"] > 1]
    print(f"\n{'='*78}")
    print(f"  ambiguous chambers examined: {len(rows)}")
    print(f"  still UNRESOLVED after using every chamber: {len(hard)}")
    for r in hard[:10]:
        print(f"    {r['surface']} H={r['H']} c1={r['c1']} c2={r['c2']} "
              f"dim={r['dim']} #fix={r['n_fixed']} "
              f"{r['completions']} -> {r['survivors']} completions, "
              f"{r['distinct_KC_after']} distinct K.C")
    print(f"  wrote {a.out}")


if __name__ == "__main__":
    main()
