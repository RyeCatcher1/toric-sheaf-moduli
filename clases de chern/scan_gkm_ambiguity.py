"""
scan_gkm_ambiguity.py -- find the SIMPLEST moduli where the GKM graph is not
forced: the tangent weights pass the GKM hypotheses (isolated fixed points,
pairwise independent weights at each point), yet the compatibility axiom
admits SEVERAL global edge completions, so "the" GKM graph -- and with it
K_M . C for the invariant curves -- is not determined by the fixed-point data.

For each weight chi at a fixed point p_i, gkm_kx.build_edges looks for the
partners p_j carrying -chi whose complementary weights agree in N*/Z.chi.
That local test is necessary, not sufficient, so a weight can have several
admissible partners; build_edges then enumerates the global completions
(one partner per weight slot) satisfying the involution and degree axioms.
`unique=False` means more than one survives.

Reports, sorted by #fixed points:
  * how many distinct completions there are,
  * whether they give DIFFERENT multisets of K_M . C  (if they all agree, the
    ambiguity is harmless for -K_M ampleness; if not, the invariant itself is
    undetermined).

    python scan_gkm_ambiguity.py --max-dim 6 --budget 600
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
from search_gkm_fano import SURFACES, cases, quiet


def analyse_edges(rays, H, c1, c2, max_delta):
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    fps = []
    for layer in d["layers"]:
        for idx, ent in enumerate(layer["entries"]):
            wts = []
            for w, mult in (ent.get("ext1_weights") or {}).items():
                if mult > 0:
                    wts.extend([tuple(int(x) for x in w)] * mult)
            fps.append(gkm_kx.FixedPoint(
                f"d{layer['d']}.{idx}", wts,
                meta=dict(d=layer["d"], A=ent.get("A"),
                          deltas=ent.get("deltas"), pattern=ent.get("pattern"))))
    if not fps:
        return dict(status="empty")
    if not gkm_kx.check_finitely_many_fixed_points(fps)[0]:
        return dict(status="not-GKM: positive-dimensional fixed loci")
    if not gkm_kx.check_pairwise_independent(fps)[0]:
        return dict(status="not-GKM: dependent tangent weights")

    xi = gkm_kx.default_general_weight(2)
    res = quiet(gkm_kx.build_edges, fps, xi)
    comps = res.get("completions") or []
    kcs = {tuple(sorted(c["KC_multiset"].items())) for c in comps}
    return dict(status="ok", unique=bool(res["unique"]), n_fixed=len(fps),
                n_completions=len(comps), n_distinct_KC=len(kcs),
                n_multi=res.get("n_multi"), n_no_partner=res.get("n_no_partner"),
                too_many=res.get("too_many_completions"),
                KC_multisets=[dict(c["KC_multiset"]) for c in comps],
                fps=fps, res=res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surfaces", default=",".join(SURFACES))
    ap.add_argument("--max-dim", type=int, default=6)
    ap.add_argument("--max-delta", type=int, default=3)
    ap.add_argument("--hbox", type=int, default=3)
    ap.add_argument("--per-surface-H", type=int, default=3)
    ap.add_argument("--budget", type=float, default=600)
    ap.add_argument("--out", default="gkm_ambiguity.json")
    a = ap.parse_args()

    names = [s for s in a.surfaces.split(",") if s in SURFACES]
    todo = list(cases(names, a.max_dim, a.hbox, a.per_surface_H))
    print(f"{len(todo)} candidate cases")

    rows, t0 = [], time.time()
    for i, (name, rays, H, c1, c2, dim) in enumerate(todo, 1):
        if time.time() - t0 > a.budget:
            print(f"[budget reached after {i-1} cases]")
            break
        try:
            r = analyse_edges(rays, H, c1, c2, a.max_delta)
        except Exception as exc:                        # noqa: BLE001
            r = dict(status=f"error: {exc}")
        if r["status"] != "ok":
            continue
        row = dict(surface=name, rays=[list(x) for x in rays], H=H, c1=c1,
                   c2=c2, dim=dim,
                   **{k: v for k, v in r.items() if k not in ("fps", "res")})
        rows.append(row)
        tag = "FORCED  " if r["unique"] else "AMBIGUOUS"
        print(f"  {tag} {name:5s} H={H} c1={c1} c2={c2} dim={dim} "
              f"#fix={r['n_fixed']:3d} completions={r['n_completions']} "
              f"distinct K.C multisets={r['n_distinct_KC']}", flush=True)

    amb = [r for r in rows if not r["unique"]]
    amb.sort(key=lambda r: (r["n_fixed"], r["dim"]))
    print(f"\n{'='*78}")
    print(f"  {len(rows)} GKM cases | forced {sum(1 for r in rows if r['unique'])}"
          f" | AMBIGUOUS {len(amb)}")
    for r in amb[:10]:
        print(f"    {r['surface']} rays={r['rays']} H={r['H']} c1={r['c1']} "
              f"c2={r['c2']} dim={r['dim']} #fix={r['n_fixed']} "
              f"completions={r['n_completions']} distinct K.C={r['n_distinct_KC']}")
    with open(a.out, "w") as f:
        json.dump(rows, f, indent=1)
    print(f"  wrote {a.out}")


if __name__ == "__main__":
    main()
