"""
gkm_chamber_transfer.py -- can a neighbouring chamber resolve an ambiguous
GKM graph?

The tangent weights Ext^1(E,E) of a T-fixed sheaf do NOT depend on H; the
polarisation only decides WHICH sheaves are stable.  So two chambers give two
fixed-point sets drawn from the same universe of toric sheaves, overlapping in
the sheaves stable on both sides.  If the graph is FORCED in one chamber, its
edges between shared sheaves are genuine invariant curves of that moduli, and
one may hope they constrain the completions in the ambiguous chamber.

This script, for one (c1, c2) and two polarisations:

  1. lists the fixed sheaves of each chamber, keyed intrinsically by
     (d, A, Delta, pattern) so they can be matched across chambers;
  2. reports which sheaves are shared, which are only stable on one side;
  3. builds the GKM edges in each chamber;
  4. takes the edges of the FORCED chamber that join two SHARED sheaves and
     checks how many completions of the ambiguous chamber contain them all.

PROPOSITION (this is valid, not heuristic).  Let H1, H2 be ample with c1.Hi
odd, and U := {E stable for both} (open in each M_i).  Let p, q in U be
T-fixed and let C be a T-invariant curve of M_2 joining them.  Then C lies in
U, so it is also an edge of M_1, with the SAME tangent weights and the SAME
K.C.  Proof: Z := M_2 minus U is closed (stability is open in families) and
T-invariant (T preserves each divisor class, so it preserves H-stability).
C minus {p, q} is a single 1-dimensional orbit O with closure C.  If C met Z
anywhere else it would contain O, hence C, hence p and q -- contradiction.
So C is inside U; being proper it is closed in M_1.  And since U is open in
both, T_pM_1 = T_pU = T_pM_2 and N_{C/M_1} = N_{C/U} = N_{C/M_2}.

By symmetry the edges joining two SHARED fixed points are the SAME set in
both chambers, so the transfer is an EQUALITY constraint, not just an
inclusion: a completion of the ambiguous chamber must reproduce exactly the
shared-to-shared edges of the forced chamber -- no more, no less.

Note the flip structure is never used: the chambers need not be adjacent.
What this does NOT give is the edges through fixed sheaves that are unstable
on the other side; those stay free, so the transfer need not always decide.

    python gkm_chamber_transfer.py --rays "(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)" \
        --c1 1,0,1,0 --c2 1 --H1 1,3,4,2 --H2 1,3,3,1
"""
import argparse
import io
import os
import re
import sys
from contextlib import redirect_stdout

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "calculo_numeros_de_betti"))

import gkm_kx
from betti_general import build_fan_from_rays


def quiet(fn, *a, **k):
    with redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def chamber(rays, H, c1, c2, max_delta):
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
    xi = gkm_kx.default_general_weight(2)
    res = quiet(gkm_kx.build_edges, fps, xi) if fps else None
    return dict(fps=fps, keys=keys, res=res, dim=d["exp_dim"], total=d["total"])


def edge_keys(comp, keys):
    """Edges of one completion as unordered pairs of intrinsic keys."""
    return {frozenset((keys[i], keys[j])) for (i, j) in
            (e["pair"] for e in comp["edges"])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rays", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    ap.add_argument("--H1", required=True, help="the ambiguous chamber")
    ap.add_argument("--H2", required=True, help="the comparison chamber")
    ap.add_argument("--max-delta", type=int, default=3)
    argv = sys.argv[1:]
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H1", "--H2") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}"); i += 2
        else:
            fx.append(argv[i]); i += 1
    a = ap.parse_args(fx)

    rays = [(int(x), int(y)) for x, y in
            re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    c1 = [int(x) for x in a.c1.split(",")]
    H1 = [int(x) for x in a.H1.split(",")]
    H2 = [int(x) for x in a.H2.split(",")]

    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    k = len(fan.pic_basis)

    def iv(x, y):
        return sum(x[p] * y[q] * int_matrix[p][q] for p in range(k) for q in range(k))

    C = {}
    for tag, H in (("H1", H1), ("H2", H2)):
        C[tag] = chamber(rays, H, c1, a.c2, a.max_delta)
        r = C[tag]["res"]
        hd = [iv(H, D_in_basis[i]) for i in range(len(rays))]
        print(f"{tag} = {H}  H.D_rho={hd}  c1.H={iv(c1, H)}  "
              f"dim={C[tag]['dim']}  fixed points={len(C[tag]['fps'])}  "
              f"unique graph={r['unique'] if r else None}  "
              f"completions={len(r['completions']) if r else 0}")

    k1, k2 = C["H1"]["keys"], C["H2"]["keys"]
    s1, s2 = set(k1), set(k2)
    shared = s1 & s2
    print(f"\nshared fixed sheaves: {len(shared)}   "
          f"only in H1: {len(s1 - s2)}   only in H2: {len(s2 - s1)}")
    for tag, only in (("H1", s1 - s2), ("H2", s2 - s1)):
        for key in sorted(only):
            d_, A, D, pat = key
            print(f"   only {tag}: d={d_} A={list(A)} D={list(D)} {pat}")

    r2 = C["H2"]["res"]
    if not (r2 and r2["unique"]):
        print("\nH2 is not forced either -- no constraint to transfer.")
        return
    forced = edge_keys(r2["completions"][0], k2)
    forced_shared = {e for e in forced if all(x in shared for x in e)}
    print(f"\nH2 graph is forced: {len(forced)} edges, "
          f"{len(forced_shared)} of them join two SHARED sheaves")

    r1 = C["H1"]["res"]
    print(f"\nH1 completions: {len(r1['completions'])}")
    for n, comp in enumerate(r1["completions"], 1):
        ek = edge_keys(comp, k1)
        missing = forced_shared - ek
        kc = dict(comp["KC_multiset"])
        print(f"  completion {n}: K.C multiset={ {str(x): y for x, y in kc.items()} }"
              f"   contains all {len(forced_shared)} transferred edges: "
              f"{not missing}" + (f"   (misses {len(missing)})" if missing else ""))
    # EQUALITY, not inclusion: by the symmetric argument the shared-to-shared
    # edges must coincide in the two chambers.
    ok = []
    for n, comp in enumerate(r1["completions"], 1):
        e1 = {e for e in edge_keys(comp, k1) if all(x in shared for x in e)}
        if e1 == forced_shared:
            ok.append(n)
    print(f"\n  completions whose shared-to-shared edges EQUAL those of H2: {ok}")
    if len(ok) == 1:
        print("  => the ambiguity is RESOLVED: only this completion is possible.")
    elif not ok:
        print("  => NO completion matches.  Something is inconsistent: check that")
        print("     the fixed sheaves were matched correctly across the chambers.")
    else:
        print("  => narrows the options but does not decide; the free edges all")
        print("     run through sheaves that are unstable on the other side.")


if __name__ == "__main__":
    main()
