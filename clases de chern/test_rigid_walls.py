"""Consistency tests for rigid_walls.py.

  python test_rigid_walls.py [--nmax 8] [--B 3] [--samples 6] [--Dmax 9]

Checks, for random ample H (whole cone) and every parity eps with an anchor:
  * P(M_H) has nonnegative coefficients, is palindromic, degree dim M;
  * P(M_H) does not depend on the anchor fibre f;
  * b0 from P equals the signed rigid-wall count;
  * Walter: b0 <= 1 whenever some ruling has H.(K+f) < 0.
"""
import argparse, itertools, sys
import numpy as np
from rigid_walls import (Surface, enumerate_surfaces, poincare_M, b0_rigid,
                         anchors_for, sample_ells)


def parities(S):
    for bits in itertools.product((0, 1), repeat=S.k):
        if any(bits) and anchors_for(S, bits):
            yield bits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=8)
    ap.add_argument("--B", type=int, default=3)
    ap.add_argument("--samples", type=int, default=4)
    ap.add_argument("--Dmax", type=int, default=9)
    ap.add_argument("--max-parities", type=int, default=12)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    by2 = enumerate_surfaces(9, 2)
    assert sum(len(v) for v in by2.values()) + 1 == 16, "reflexive count"

    by = enumerate_surfaces(a.nmax, a.B)
    n_checked = 0; fails = []; b0_hist = {}
    for n in range(4, a.nmax + 1):
        for s in by[n]:
            S = Surface(s)
            ells = sample_ells(S, a.samples, bad_only=False, rng=rng)
            pars = list(parities(S))
            rng.shuffle(pars)
            for eps in pars[:a.max_parities]:
                e2 = int(np.array(eps) @ S.G @ np.array(eps))
                for Delta in range(4, a.Dmax + 1):
                    if (Delta + e2) % 4:
                        continue
                    for ell in ells:
                        polys = set(); on_wall = False
                        for fi in anchors_for(S, eps):
                            P, used, ow = poincare_M(S, ell, eps, Delta, S.fibrations[fi][1])
                            on_wall |= ow
                            polys.add(tuple(P))
                        if on_wall:
                            continue
                        n_checked += 1
                        tag = (S.label(), tuple(ell.tolist()), eps, Delta)
                        if len(polys) != 1:
                            fails.append(("anchor-dependent", tag, polys)); continue
                        P = list(polys.pop())
                        if P != [0]:
                            if min(P) < 0: fails.append(("negative", tag, P))
                            if P != P[::-1]: fails.append(("not palindromic", tag, P))
                            if len(P) - 1 != Delta - 3: fails.append(("degree", tag, P))
                        b0 = P[0]
                        rig = b0_rigid(S, ell, Delta).get(tuple(eps), {})
                        assert rig is not None  # poincare_M saw no wall through H
                        rc = {rig.get(fi, 0) for fi in anchors_for(S, eps)}
                        if rc != {b0}:
                            fails.append(("rigid count", tag, b0, rc))
                        if b0 >= 2 and S.walter_holds(ell):
                            fails.append(("WALTER", tag, P))
                        b0_hist[b0] = b0_hist.get(b0, 0) + 1
        print(f"n<={n}: checked {n_checked}, fails {len(fails)}, b0 histogram {b0_hist}")
        sys.stdout.flush()
    for f in fails[:30]:
        print("FAIL", f)
    print("OK" if not fails else f"{len(fails)} FAILURES")


if __name__ == "__main__":
    main()
