"""
betti_corrected.py  --  post-process the fixed-locus enumeration so that a
positive-dimensional T-fixed component F is counted ONCE with its true
Poincare polynomial P_t(F), instead of once per Bialynicki-Birula stratum.

Does NOT touch the original pipeline (betti_general / moduli_viewer_general):
it just calls precompute_all_loci and re-assembles the Betti polynomial.

The rule
--------
Group the enumerated loci by  (layer d, A, Delta, config-signature).  Inside a
group, split by (n_plus, n_zero):

  * n_zero == 0 :  each locus is a genuine isolated fixed point.
                   contribute   (#loci) * t^{2 n_i}.

  * n_zero  > 0 :  the loci are the PGL_2 orbit-type strata of a single
                   connected fixed component
                       F = ( prod_{rho: Delta_rho>0} P^1 ) //_w PGL_2 ,
                       w_rho = (H . D_rho) * Delta_rho          (polygon space)
                   with dim F = n_zero = n - 3   (n = # active rays).
                   contribute   1 * t^{2 n_plus} * P_t(F).

P_t(F) for the polygon space
----------------------------
  n <= 3 : point            -> 1
  n == 4 : Mbar_{0,4} = P^1  -> 1 + t^2        (true for every generic weight)
  n >= 5 : depends on the weight chamber.  We return the Deligne-Mumford
           value  P_t(Mbar_{0,n})  (from poincare_m0n) and FLAG it: for weights
           outside the DM chamber the real F is a blow-down of Mbar_{0,n} and
           has smaller Betti, so the DM value is an upper bound.
"""
import os
import re
import sys
from collections import defaultdict
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir)))

from loci_cache import get_loci
from betti_general import build_fan_from_rays
from polygon_space import polygon_poincare      # weight-chamber-aware P_t(F)


def _polymul_add(acc, poly, shift, mult):
    for i, b in enumerate(poly):
        d = shift + i
        while len(acc) <= d:
            acc.append(0)
        acc[d] += mult * b


def _fmt(betti):
    ts = [f"{c}t^{2*i}" if i else str(c) for i, c in enumerate(betti) if c]
    return " + ".join(ts) if ts else "0"


def _pal(betti):
    b = list(betti)
    while b and b[-1] == 0:
        b.pop()
    return b == b[::-1]


def _blocks(pattern_str):
    """Parse "(frozenset({0, 3}), frozenset({2, 4}), ...)" -> [[0,3],[2,4],...].
    Returns None for the 'None' / "'single'" degenerate patterns."""
    if pattern_str in ("None", "'single'", "single"):
        return None
    out = []
    for grp in re.findall(r"frozenset\(\{([^}]*)\}\)", pattern_str):
        grp = grp.strip()
        out.append([int(x) for x in grp.split(",")] if grp else [])
    return out or None


# ----------------------------------------------------------------------
def raw_from_layers(layers):
    """Reproduce the pipeline's assembly: sum over strata of
    t^{2 n_i} (1+t^2)^{n_zero}."""
    raw = []
    for layer in layers:
        for ent in layer["entries"]:
            _polymul_add(raw, [comb(ent["n_zero"], j)
                               for j in range(ent["n_zero"] + 1)],
                         ent["n_i"], 1)
    return raw


def corrected_from_layers(layers, e, HD):
    """Regroup: one connected fixed component F per (d, A, Delta, config)
    x (n_i, n_plus, n_zero) subgroup; count it ONCE with P_t(F) from
    polygon_space.  Returns (corrected_betti_list, notes)."""
    corr = []
    notes = []
    for layer in layers:
        d = layer["d"]
        groups = defaultdict(list)
        for ent in layer["entries"]:
            sig = (tuple(ent["A"]), tuple(ent["deltas"]),
                   repr(ent.get("config", {}).get("partition")))
            groups[sig].append(ent)

        for (A, Dl, cfgsig), ents in groups.items():
            sub = defaultdict(list)
            for ent in ents:
                sub[(ent["n_i"], ent["n_plus"], ent["n_zero"])].append(ent)

            for (ni, npl, nz), lst in sub.items():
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
                mismatch = "" if n_eff - 3 == nz else \
                    f"  [!! n_eff-3={n_eff-3} != n_zero={nz}]"
                Fb, how = polygon_poincare(n_eff, w_eff)
                _polymul_add(corr, Fb, npl, 1)
                notes.append(
                    f"  d={d} A={A} Delta={Dl}: {len(lst)} strata -> ONE F, "
                    f"n_eff={n_eff} pts (dim {nz}), w_eff={w_eff}{mismatch}\n"
                    f"        F = {how}\n"
                    f"        P_t(F) = {_fmt(Fb)},  contributes t^{2*npl}*({_fmt(Fb)})")
    return corr, notes


def corrected_betti(rays, H, c1, c2, max_delta=4, verbose=True,
                    mode=None, md_max=14):
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    e = len(rays)
    k = len(fan.pic_basis)

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    HD = [iv(H, D_in_basis[i]) for i in range(e)]

    if mode is None:
        d = get_loci(rays, H, c1, c2, max_delta, verbose=verbose)
    else:
        from loci_cache import get_loci_mode
        d = get_loci_mode(rays, H, c1, c2, mode, max_delta, md_max, verbose)
        max_delta = d["max_delta_used"]
    layers, code_betti, exp_dim, total = (d["layers"], d["betti"],
                                          d["exp_dim"], d["total"])

    raw = raw_from_layers(layers)
    corr, notes = corrected_from_layers(layers, e, HD)

    if verbose:
        print(f"\nSurface: {e} rays   c1={c1} c2={c2}   exp dim M = {exp_dim}")
        print(f"H.D_i = {HD}")
        print(f"total enumerated loci = {total}")
        print("\npositive-dimensional components regrouped:")
        for nt in notes:
            print(nt)
        print(f"\n  pipeline  P_t = {_fmt(raw)}"
              f"   chi={sum(raw)}   palindromic={_pal(raw)}")
        print(f"  CORRECTED P_t = {_fmt(corr)}"
              f"   chi={sum(corr)}   palindromic={_pal(corr)}")
        if "stop" in d:
            from effective_bound import stop_line
            print("  " + stop_line(d["stop"]))

    return raw, corr, code_betti


# ----------------------------------------------------------------------
if __name__ == "__main__":
    import argparse
    import re

    ap = argparse.ArgumentParser()
    ap.add_argument("--rays", required=True)
    ap.add_argument("--H", required=True)
    ap.add_argument("--c1", required=True)
    ap.add_argument("--c2", type=int, required=True)
    from effective_bound import add_mode_args, resolve_mode
    add_mode_args(ap)
    argv = sys.argv[1:]
    fx = []
    i = 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}")
            i += 2
        else:
            fx.append(argv[i])
            i += 1
    a = ap.parse_args(fx)
    rays = [(int(x), int(y)) for x, y in re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    H = [int(x) for x in a.H.split(",")]
    c1 = [int(x) for x in a.c1.split(",")]
    from effective_bound import cli_check
    cli_check(rays, H, c1)
    mode, md = resolve_mode(a)
    corrected_betti(rays, H, c1, a.c2, md, mode=mode, md_max=a.md_max)
