"""
betti_corrected_torsion.py -- extends betti_corrected.py's regrouping to the
d>=1 (torsion) layers.

Rule at layer d (d=0 is the special case "partition = all zero"):
  group entries by (A, Delta, config['partition'])   -- the discrete
  "torsion site": which cone(s) host the length-d singularity.  Inside that
  group, sub-group by (n_i, n_zero) exactly as at d=0 (same (A,Delta,site)
  can still contain several distinct isolated points with different n_i).

  n_zero == 0  ->  isolated points, contribute (#entries) * t^{2 n_i}.

  n_zero  > 0  ->  ONE connected fixed component G.  Model it as a FIBER
  BUNDLE  G -> F  where F is the polygon space of the UNDERLYING BUNDLE's
  Klyachko lines (exactly as at d=0: take the finest bundle pattern that
  occurs in this subgroup, n_eff points, weights w_eff) and the fiber is
  (P^1)^k with k = n_zero - dim(F) (whatever continuous freedom is left
  once F's own dimension is accounted for -- e.g. the torsion attaching
  direction).  By Leray-Hirsch for such towers:
        P_t(G) = (1+t^2)^k * P_t(F)
  contributing  t^{2 n_i} * P_t(G)  once.
"""
import os
import re
import sys
from collections import defaultdict
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from loci_cache import get_loci
from betti_general import build_fan_from_rays
from polygon_space import polygon_poincare
from betti_corrected import _blocks, _fmt, _pal, _polymul_add


def corrected_betti_all_layers(rays, H, c1, c2, max_delta, verbose=True):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e = len(rays)
    k = len(fan.pic_basis)

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    HD = [iv(H, D_in_basis[i]) for i in range(e)]

    d = get_loci(rays, H, c1, c2, max_delta, verbose=verbose)
    layers = d["layers"]

    corr = []
    notes = []
    mismatches = 0

    for layer in layers:
        dd = layer["d"]
        groups = defaultdict(list)
        for ent in layer["entries"]:
            sig = (tuple(ent["A"]), tuple(ent["deltas"]), ent["config"]["partition"])
            groups[sig].append(ent)

        for (A, Dl, partition), ents in groups.items():
            sub = defaultdict(list)
            for ent in ents:
                sub[(ent["n_i"], ent["n_zero"])].append(ent)

            for (ni, nz), lst in sub.items():
                if nz == 0:
                    _polymul_add(corr, [1], ni, len(lst))
                    continue

                active = [i for i in range(e) if Dl[i] > 0]
                fine = None
                for ent in lst:
                    bl = _blocks(ent["pattern"])
                    if bl is None:
                        continue
                    bl = [b for b in bl if b]
                    if fine is None or len(bl) > len(fine):
                        fine = bl
                if fine is None:
                    fine = [[i] for i in active]
                n_eff = len(fine)
                w_eff = [sum(HD[i] * Dl[i] for i in blk) for blk in fine]
                dimF = max(n_eff - 3, 0)
                Fb, how = polygon_poincare(n_eff, w_eff) if n_eff >= 4 else ([1], "point")
                kfib = nz - dimF
                if kfib < 0:
                    mismatches += 1
                    kfib = 0          # shouldn't happen; guard rail
                Gb = []
                _polymul_add(Gb, Fb, 0, 1)                    # start = F
                fiber = [comb(kfib, j) for j in range(kfib + 1)]   # (1+t^2)^kfib
                Gb2 = []
                _polymul_add(Gb2, fiber, 0, 1)
                # convolve Gb (=F) with fiber -> G = F * (1+t^2)^kfib
                Gfull = []
                for i, a in enumerate(Fb):
                    _polymul_add(Gfull, fiber, i, a)

                _polymul_add(corr, Gfull, ni, len(lst) and 1)
                notes.append(
                    f"  d={dd} A={A} Delta={Dl} site={partition}: {len(lst)} strata -> "
                    f"ONE G (n_i={ni}, dim G={nz})\n"
                    f"        base F: n_eff={n_eff} pts, w_eff={w_eff}, dim F={dimF} "
                    f"-> {how}, P_t(F)={_fmt(Fb)}\n"
                    f"        fiber (P^1)^{kfib}: P_t={_fmt(fiber)}\n"
                    f"        P_t(G) = P_t(F)*(1+t^2)^{kfib} = {_fmt(Gfull)}   "
                    f"contributes t^{2*ni}*P_t(G)")

    if verbose:
        print(f"\n{'='*70}\nFULL Mbar assembly (all layers, fiber-bundle model for d>=1)")
        print(f"mismatches (k<0, clipped to 0): {mismatches}")
        for nt in notes:
            print(nt)
        print(f"\n  CORRECTED (all layers) P_t = {_fmt(corr)}"
             f"   chi={sum(corr)}   palindromic={_pal(corr)}")

    return corr, notes, mismatches


if __name__ == "__main__":
    rays = [(1, 0), (0, 1), (-1, 0), (-1, -1), (0, -1)]
    H = [2, 3, 2]
    c1 = [-2, -1, 2]
    c2 = 1
    corrected_betti_all_layers(rays, H, c1, c2, max_delta=3)
