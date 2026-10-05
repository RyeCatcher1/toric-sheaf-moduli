"""
verify_component_local.py -- verify ONE connected fixed component without
assembling the whole moduli space.

Assembling P_t(Mbar) for a dim-11 case is hopeless, but the claim under test

    F_alpha = ( (P^1)^b //_w PGL_2 )  x  (P^1)^{n_free}
    P_t(F_alpha) = P_t(polygon space) * (1+t^2)^{n_free}

is LOCAL to one (A, Delta) family.  So enumerate only that family:

  * all stable Klyachko patterns with the given (A, Delta)   [cheap]
  * all depth-d torsion configs on each                      [cheap]
  * Ext^1 -> n_+, n_0 for each (pattern, config)             [only these]

Then test:

  C3  no stratum may have (b-3)+n_free > n_0 -- the lines plus the torsion
      can never carry more moduli than Ext^1_T allows.  Genuine necessary
      condition.

  C5  THE product test.  Fix the pattern (so the polygon-space factor is
      held constant) and vary only n_free: n_0 must shift by exactly
      n_free.  That is what P_t(F) = P_t(polygon) * (1+t^2)^{n_free}
      asserts at the level of dimensions.

  dim For every generic stratum, dim( polygon x (P^1)^{n_free} ) == n_0.

NOT tested, because they are NOT valid: "n_0 constant on an n_+ class" and
"one generic stratum per n_+ class".  Several distinct components can share
the same n_+ with different dimensions and different P_t -- already true in
dP7 c2=0, where two P^1's both sit at n_+=2.  An earlier version of this
script asserted both and produced bogus failures.

Usage:
  python verify_component_local.py --rays "(1,0),(1,1),(0,1),(-1,-1),(-1,-2),(0,-1)" \
      --H 2,2,1,0 --c1 1,0,0,1 --c2 3 --d 3 \
      --A 0,0,-2,-2,-2,-1 --Delta 3,0,3,1,1,1
"""
import argparse
import io
import os
import re
import sys
from collections import defaultdict
from contextlib import redirect_stdout

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

from betti_corrected import _blocks, _fmt
from betti_general import (build_fan_from_rays, build_bundle, search_stable,
                           compute_ext1, compute_ext1_with_m, enumerate_d_configs)
from betti_helpers import (compute_E_intersection, m_from_E_intersection,
                           classify_weights_fast)
from polygon_space import polygon_poincare


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rays", required=True)
    ap.add_argument("--H", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--A", required=True)
    ap.add_argument("--Delta", required=True)
    ap.add_argument("--max-delta", type=int, default=3)
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H", "--A", "--Delta") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}"); i += 2
        else:
            fx.append(argv[i]); i += 1
    a = ap.parse_args(fx)

    rays = [(int(x), int(y)) for x, y in re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    H = [int(x) for x in a.H.split(",")]
    c1 = [int(x) for x in a.c1.split(",")]
    A0 = tuple(int(x) for x in a.A.split(","))
    D0 = tuple(int(x) for x in a.Delta.split(","))

    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e, k = len(rays), len(fan.pic_basis)

    def iv(x, y):
        return sum(x[p] * y[q] * int_matrix[p][q] for p in range(k) for q in range(k))

    HD = [iv(H, D_in_basis[i]) for i in range(e)]
    print(f"H.D_rho = {HD}   c1.H = {iv(c1,H)}   c1^2 = {iv(c1,c1)}   "
          f"dim M = {4*a.c2 - iv(c1,c1) - 3}")

    buf = io.StringIO()
    with redirect_stdout(buf):
        vbs = search_stable(fan, D_in_basis, int_matrix, c1, H, a.max_delta)
    fam = [v for v in vbs if tuple(v["A"]) == A0 and tuple(v["deltas"]) == D0]
    print(f"stable bundles with this (A,Delta): {len(fam)}  "
          f"(c2 values: {sorted({v['c2'] for v in fam})})")
    fam = [v for v in fam if v["c2"] == a.c2 - a.d]
    print(f"  of which c2 = {a.c2}-{a.d} = {a.c2-a.d}: {len(fam)}")

    # Cheap pre-pass: how much Ext^1 work is there?  (Ext^1 is sympy and is
    # by far the bottleneck, so report the size before spending it.)
    plan = []
    for vb in fam:
        bundle = build_bundle(fan, vb["A"], vb["deltas"], vb["lines"])
        with redirect_stdout(buf):
            cfgs = enumerate_d_configs(bundle, a.d)
        bl = _blocks(str(vb["pattern"]))
        nb = len([b for b in bl if b]) if bl else 0
        plan.append((vb, bundle, cfgs, nb))
    total = sum(len(c) for _, _, c, _ in plan)
    print(f"  patterns x configs = {total} Ext^1 computations "
          f"(b values: {sorted({nb for *_, nb in plan})})", flush=True)
    # Do the b>=5 patterns FIRST so the interesting class surfaces early.
    plan.sort(key=lambda t: -t[3])

    strata = []
    done = 0
    for vb, bundle, cfgs, nb in plan:
        bl = _blocks(str(vb["pattern"]))
        blocks = [b for b in bl if b] if bl else []
        nc = fan.num_cones()
        base_E = {ci: compute_E_intersection(bundle, ci, padding=max(a.d + 2, 6))
                  for ci in range(nc)}
        print(f"  b={nb}: {len(cfgs)} configs ...", flush=True)
        for cfg in cfgs:
            done += 1
            if done % 25 == 0:
                print(f"    {done}/{total}", flush=True)
            E_mod = {}
            for ci in range(nc):
                em = dict(base_E[ci])
                for pt in cfg["positions"].get(ci, ()):
                    em[pt] = em.get(pt, 0) - 1
                E_mod[ci] = em
            md = {ci: m_from_E_intersection(E_mod[ci]) for ci in range(nc)}
            ext1 = compute_ext1_with_m(fan, md)
            wc = classify_weights_fast(ext1) if ext1 else {"n_i": 0, "zero": 0}
            strata.append(dict(b=nb, blocks=blocks, n_free=cfg.get("n_free", 0),
                               n_plus=wc["n_i"], n_zero=wc["zero"],
                               pattern=str(vb["pattern"])))
    print(f"strata in this (A,Delta) family at d={a.d}: {len(strata)}\n")

    import json
    json.dump(strata, open("verify_component_local.json", "w"), indent=1)
    print("  (per-stratum data saved to verify_component_local.json)\n")

    # Group by (n_+, n_0), NOT by n_+ alone.  n_0 is constant on a CONNECTED
    # COMPONENT, not on an n_+ class: several distinct components can share
    # the same n_+ and have different dimensions.  (Already true in dP7
    # c2=0, where two P^1's both sat at n_+=2.)  An earlier version of this
    # script grouped by n_+ and reported bogus failures because of it.
    byplus = defaultdict(list)
    for s in strata:
        byplus[(s["n_plus"], s["n_zero"])].append(s)

    # C5 -- the DIRECT product test.  Fix a pattern (so the polygon-space
    # factor is fixed) and vary only n_free: n_0 must increase by exactly
    # n_free, which is what P_t(F) = P_t(polygon) * (1+t^2)^{n_free} asserts
    # at the level of dimensions.
    bypat = defaultdict(dict)
    for s in strata:
        bypat[(s["pattern"], s["n_plus"])].setdefault(s["n_free"], set()).add(
            s["n_zero"])
    c5bad, c5good = [], []
    for (pat, npl), byfree in bypat.items():
        if len(byfree) < 2:
            continue
        base = min(byfree)
        for nf, nzs in sorted(byfree.items()):
            for nz in nzs:
                exp = min(byfree[base]) + (nf - base)
                (c5good if nz == exp else c5bad).append(
                    (pat, npl, base, nf, nz, exp))
    print(f"C5 (fix pattern, vary n_free: n_0 must shift by exactly n_free): "
          f"{len(c5good)} ok, {len(c5bad)} violations")
    for r in c5bad[:5]:
        print(f"    VIOLATION pattern={r[0]} n_+={r[1]} n_free {r[2]}->{r[3]} "
              f"gave n_0={r[4]}, expected {r[5]}")
    print()

    allok = not c5bad
    shapes_seen = {}
    for (npl, nz0) in sorted(byplus):
        cls = byplus[(npl, nz0)]
        gen = [s for s in cls if max(s["b"] - 3, 0) + s["n_free"] == s["n_zero"]]
        over = [s for s in cls if max(s["b"] - 3, 0) + s["n_free"] > s["n_zero"]]
        bs = sorted({s["b"] for s in cls})
        fs = sorted({s["n_free"] for s in cls})
        grid = {(s["b"], s["n_free"]) for s in cls}
        full = all((b, f) in grid for b in bs for f in fs)

        # C3 -- no stratum may have more line+torsion freedom than Ext^1_T
        # allows.  This one is a genuine necessary condition.
        c3ok = not over
        # NOTE: distinct components CAN share (n_+, n_0) and still have
        # different weights or even different P_t -- e.g. two b=4 components
        # with w=(1,1,2,3) and w=(1,2,2,2) are both P^1.  So "all generic
        # strata of a class look alike" is NOT a valid test and is not made
        # one here; we only list the shapes.
        shapes = {(s["b"], s["n_free"],
                   tuple(sorted(sum(HD[i] * D0[i] for i in blk)
                                for blk in s["blocks"]))) for s in gen}
        allok &= c3ok

        star = "  <<< b>=5 AND n_free>=1" if any(
            s["b"] >= 5 and s["n_free"] >= 1 for s in gen) else ""
        print(f"n_+={npl:3d} n_0={nz0} : {len(cls):4d} strata | components "
              f"(generic strata): {len(gen):3d} | b's {bs} | n_free's {fs} "
              f"| grid {full} | shapes {len(shapes)}{star}")
        if not c3ok:
            print(f"    [FAIL C3] {len(over)} strata with (b-3)+n_free > n_0")
        for sh in shapes:
            if sh in shapes_seen:
                continue
            shapes_seen[sh] = True
            b_, nf_, w_ = sh
            Fb, how = polygon_poincare(b_, list(w_))
            P = list(Fb)
            for _ in range(nf_):
                P = [(P[i] if i < len(P) else 0) + (P[i-1] if i else 0)
                     for i in range(len(P) + 1)]
            print(f"      F = [{how}] x (P^1)^{nf_} :  P_t = {_fmt(P)}"
                  f"   dim {len(P)-1} vs n_0 {nz0}: "
                  f"{'OK' if len(P)-1 == nz0 else 'MISMATCH'}")
            allok &= (len(P) - 1 == nz0)

    print("\n" + "=" * 70)
    print("VERDICT:", "ALL LOCAL TESTS PASS" if allok else "SOME TEST FAILED")


if __name__ == "__main__":
    main()
