"""
gkm_failure_examples.py -- explicit, minimal examples of the three ways the
GKM description of M(r=2, c1, c2) can fail, with the offending data printed.

  (1) AMBIGUOUS GRAPH.  The GKM hypotheses hold (isolated fixed points,
      pairwise independent tangent weights), but the compatibility axiom does
      not determine the edges: some weight slot has several admissible
      partners and more than one global completion survives the involution and
      degree axioms.  If the completions disagree on the multiset of K_M . C,
      the invariant itself is not determined by the fixed-point data.

  (2) n_0 > 0.  Some fixed locus is positive-dimensional (a zero tangent
      weight), so the fixed points are not isolated and GKM does not apply.

  (3) DEPENDENT WEIGHTS.  Fixed points are isolated (n_0 = 0 everywhere) but
      at some point two tangent weights are parallel, so that point has no
      well-defined "direction" decomposition and the GKM axioms fail.

    python gkm_failure_examples.py
    python gkm_failure_examples.py --only 1
"""
import argparse
import io
import os
import sys
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from betti_general import build_fan_from_rays

DP6 = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
P2 = [(1, 0), (0, 1), (-1, -1)]
DP7 = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]

EXAMPLES = {
    1: ("AMBIGUOUS GKM GRAPH", dict(rays=DP6, H=[1, 3, 4, 2], c1=[1, 0, 1, 0],
                                    c2=1, max_delta=3)),
    2: ("n_0 > 0 (fixed locus not isolated)",
        dict(rays=DP7, H=[2, 3, 2], c1=[0, 1, 0], c2=2, max_delta=3)),
    3: ("n_0 = 0 but DEPENDENT tangent weights",
        dict(rays=P2, H=[1], c1=[1], c2=2, max_delta=3)),
}


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def load(rays, H, c1, c2, max_delta):
    from loci_cache import get_loci
    d = quiet(get_loci, rays, H, c1, c2, max_delta, verbose=False)
    fps, meta = [], []
    for layer in d["layers"]:
        for idx, ent in enumerate(layer["entries"]):
            wts = []
            for w, mult in (ent.get("ext1_weights") or {}).items():
                if mult > 0:
                    wts.extend([tuple(int(x) for x in w)] * mult)
            name = f"d{layer['d']}.{idx}"
            fps.append(gkm_kx.FixedPoint(name, wts))
            meta.append(dict(name=name, d=layer["d"], A=list(ent["A"]),
                             Delta=list(ent["deltas"]), pattern=ent["pattern"],
                             n_zero=ent["n_zero"], n_plus=ent["n_plus"]))
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    k = len(fan.pic_basis)

    def iv(x, y):
        return sum(x[p] * y[q] * int_matrix[p][q] for p in range(k) for q in range(k))

    hd = [iv(H, D_in_basis[i]) for i in range(len(rays))]
    info = dict(dim=d["exp_dim"], total=d["total"], HD=hd,
                c1H=iv(c1, H), c1sq=iv(c1, c1))
    return fps, meta, info


def header(n, rays, H, c1, c2, info):
    print("=" * 78)
    print(f"[{n}] {EXAMPLES[n][0]}")
    print("=" * 78)
    print(f"  rays  = {rays}")
    print(f"  H     = {H}   H.D_rho = {info['HD']}   (ample: "
          f"{all(x > 0 for x in info['HD'])})")
    print(f"  c1    = {c1}   c1.H = {info['c1H']} (odd: {info['c1H'] % 2 == 1})"
          f"   c1^2 = {info['c1sq']}")
    print(f"  c2    = {c2}   dim M = {info['dim']}   fixed loci = {info['total']}")


def ex_ambiguous(rays, H, c1, c2, max_delta):
    fps, meta, info = load(rays, H, c1, c2, max_delta)
    header(1, rays, H, c1, c2, info)
    print("\n  fixed points and tangent weights Ext^1(E,E):")
    for fp, m in zip(fps, meta):
        print(f"    {fp.name:7s} A={m['A']} D={m['Delta']}")
        print(f"            pattern = {m['pattern']}")
        print(f"            weights = {list(fp.weights)}")

    xi = gkm_kx.default_general_weight(2)
    res = quiet(gkm_kx.build_edges, fps, xi)
    print(f"\n  GKM hypotheses: isolated={gkm_kx.check_finitely_many_fixed_points(fps)[0]}"
          f"   pairwise independent={gkm_kx.check_pairwise_independent(fps)[0]}")
    print(f"  weight slots with SEVERAL admissible partners: {res['n_multi']}")
    for s in res["slots"]:
        if s["status"] == "multiple":
            print(f"    at {s['point']}, weight {s['chi']}  ->  partners "
                  + ", ".join(fps[j].name for j in s["targets"]))
    comps = res["completions"]
    print(f"\n  global completions surviving involution + degree: {len(comps)}"
          f"   (unique={res['unique']})")
    seen = {}
    for c in comps:
        key = tuple(sorted((str(k), v) for k, v in c["KC_multiset"].items()))
        seen.setdefault(key, []).append(c)
    print(f"  distinct multisets of K_M . C over the invariant curves: {len(seen)}")
    for key, group in seen.items():
        kc = {int(k) if Fraction(k).denominator == 1 else k: v for k, v in key}
        amp = all(int(k) < 0 for k, _ in key if Fraction(k).denominator == 1)
        print(f"    {len(group)} completion(s): K.C multiset = {kc}"
              f"   -> -K_M ample: {amp}")
    if len(seen) > 1:
        print("\n  => the fixed-point data does NOT determine K_M . C:")
        a, b = list(seen.values())[0][0], list(seen.values())[1][0]
        ea = {p: k for p, k in ((e["pair"], e["KC"]) for e in a["edges"])}
        eb = {p: k for p, k in ((e["pair"], e["KC"]) for e in b["edges"])}
        only_a = [p for p in ea if p not in eb]
        only_b = [p for p in eb if p not in ea]
        print(f"     completion 1 has edges {only_a[:6]}")
        print(f"     completion 2 has edges {only_b[:6]}  instead")


def ex_n0(rays, H, c1, c2, max_delta):
    fps, meta, info = load(rays, H, c1, c2, max_delta)
    header(2, rays, H, c1, c2, info)
    bad = [(fp, m) for fp, m in zip(fps, meta) if m["n_zero"] > 0]
    ok, off = gkm_kx.check_finitely_many_fixed_points(fps)
    print(f"\n  isolated fixed points? {ok}   ({len(bad)} loci have n_0 > 0)")
    for fp, m in bad[:4]:
        zeros = sum(1 for w in fp.weights if w == (0, 0))
        print(f"    {fp.name:7s} d={m['d']} A={m['A']} D={m['Delta']}")
        print(f"            pattern={m['pattern']}")
        print(f"            n_0={m['n_zero']} (Ext^1 has the zero weight (0,0) "
              f"{zeros} time(s))  n_+={m['n_plus']}")
        print(f"            weights={list(fp.weights)}")
    print("\n  => a zero tangent weight means the fixed locus is positive-")
    print("     dimensional there, so GKM (isolated fixed points) does not apply.")


def ex_dependent(rays, H, c1, c2, max_delta):
    fps, meta, info = load(rays, H, c1, c2, max_delta)
    header(3, rays, H, c1, c2, info)
    ok0, _ = gkm_kx.check_finitely_many_fixed_points(fps)
    ok1, per = gkm_kx.check_pairwise_independent(fps)
    print(f"\n  isolated fixed points? {ok0}   (every n_0 = 0: "
          f"{all(m['n_zero'] == 0 for m in meta)})")
    print(f"  pairwise independent weights? {ok1}")
    for fp, m in zip(fps, meta):
        bad = per[fp.name]
        if not bad:
            continue
        print(f"    {fp.name:7s} A={m['A']} D={m['Delta']}  weights={list(fp.weights)}")
        for i, j in bad:
            u, v = fp.weights[i], fp.weights[j]
            print(f"            weights #{i}={u} and #{j}={v} are PARALLEL")
    print("\n  => two tangent directions with proportional characters: the")
    print("     1-dimensional T-orbits through the point do not separate, so")
    print("     the GKM axioms fail even though the fixed points are isolated.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", type=int, choices=[1, 2, 3])
    a = ap.parse_args()
    todo = [a.only] if a.only else [1, 2, 3]
    for n in todo:
        kw = EXAMPLES[n][1]
        {1: ex_ambiguous, 2: ex_n0, 3: ex_dependent}[n](**kw)
        print()


if __name__ == "__main__":
    main()
