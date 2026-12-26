"""
betti_bb.py -- correct Bialynicki-Birula assembly of P_t(Mbar) from the
enumerated torus-fixed loci.

    P_t(Mbar) = sum_alpha  t^{2 n_+(alpha)} * P_t(F_alpha)

summed over CONNECTED components F_alpha of Mbar^T.

The enumeration lists STRATA, not components.  The key facts that identify
which stratum is the generic point of which component:

  * n_+ and n_0 are constant on a connected component (normal weights are
    locally constant), and n_0 = dim F_alpha.

  * For a stratum with Klyachko pattern having b blocks, the lines can move
    in (P^1)^b //_w PGL_2, of dimension b-3.  So the stratum is the GENERIC
    point of its component exactly when  b - 3 == n_0.  Coarser patterns
    (b-3 < n_0) are boundary strata of that same component and must NOT be
    counted again.

  * Crucially this must be applied ACROSS ALL LAYERS d.  A component's
    generic member is locally free (d=0), but the reflexive hull jumps on a
    closed subset, so the same component also contains d>=1 strata.  Those
    automatically have too-coarse patterns, so the b-3 == n_0 test discards
    them -- grouping by layer first is what breaks this.

  * n_0 == 0 loci are honest isolated points; each counts once.

P_t(F_alpha) is the polygon space of the generic stratum's blocks (weights
merged per block), via polygon_space.polygon_poincare.
"""
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from betti_general import build_fan_from_rays
from polygon_space import polygon_poincare
from betti_corrected import _blocks, _fmt, _pal, _polymul_add, raw_from_layers


def HD_of(rays, H):
    """[H . D_rho] for each ray."""
    fan, D_in_basis, int_matrix = build_fan_from_rays(rays)
    k = len(fan.pic_basis)

    def iv(a, b):
        return sum(a[x] * b[y] * int_matrix[x][y] for x in range(k) for y in range(k))

    return [iv(H, D_in_basis[i]) for i in range(len(rays))]


def n_free_of(ent):
    """Continuous moduli of the TORSION, independent of the Klyachko lines.

    A length-d equivariant quotient F ->> Q supported at a fixed point p is a
    T-invariant line in F_p^dual, i.e. a point of P(F_p^dual) = P^1.  Normally
    the two Klyachko characters of F at p are distinct, so only the 2
    coordinate points are T-fixed and the choice is discrete.  When the two
    characters COINCIDE, T acts trivially on that P^1 and the whole Hecke
    line is pointwise fixed -- a positive-dimensional fixed component that
    has nothing to do with the lines L_rho.  The enumeration already records
    this as config['n_free']."""
    cfg = ent.get("config") or {}
    return cfg.get("n_free", 0) if isinstance(cfg, dict) else 0


def assemble_entries(entries, HD, layer_d=None):
    """Core BB assembly.  `entries` is any iterable of dicts carrying
    n_zero, n_plus, deltas, pattern and (optionally) config/n_free.
    Returns (P, comps, isolated, skipped) with P indexed by HALF-degree.

    A stratum is the generic point of its component iff its total continuous
    freedom matches the component's dimension:

        (b - 3)          from the lines, moving in (P^1)^b //_w PGL_2
      + n_free           from the torsion, moving in (P^1)^{n_free}
      == n_0             = dim F_alpha

    and then  P_t(F_alpha) = P_t(polygon space) * (1+t^2)^{n_free}."""
    P = []
    comps, skipped, isolated = [], 0, 0
    for ent in entries:
        nz, npl, Dl = ent["n_zero"], ent["n_plus"], ent["deltas"]

        if nz == 0:                       # honest isolated point
            _polymul_add(P, [1], npl, 1)
            isolated += 1
            continue

        nf = ent.get("n_free", n_free_of(ent))
        bl = _blocks(ent["pattern"])
        blocks = [b for b in bl if b] if bl else []
        nb = len(blocks)
        if max(nb - 3, 0) + nf != nz:     # boundary stratum of some component
            skipped += 1
            continue

        w_eff = [sum(HD[i] * Dl[i] for i in blk) for blk in blocks]
        Fb, how = polygon_poincare(nb, w_eff)
        if nf:                            # x (P^1)^{n_free}
            for _ in range(nf):
                Fb = [(Fb[i] if i < len(Fb) else 0) + (Fb[i - 1] if i else 0)
                      for i in range(len(Fb) + 1)]
            how += f" x (P^1)^{nf}"
        _polymul_add(P, Fb, npl, 1)
        comps.append((ent.get("_d", layer_d), npl, nz, nb, tuple(w_eff), how,
                      ent["pattern"]))
    return P, comps, isolated, skipped


def assemble_layers(layers, HD):
    """BB assembly over all layers at once (the layer index d is deliberately
    NOT used to group: a component mixes several d)."""
    flat = []
    for layer in layers:
        for ent in layer["entries"]:
            e2 = dict(ent)
            e2["_d"] = layer["d"]
            flat.append(e2)
    return assemble_entries(flat, HD)


def betti_dict(P):
    """Half-degree list -> {full_degree: coeff} (the convention used by
    betti_general.compute_betti and the GUIs)."""
    return {2 * i: c for i, c in enumerate(P) if c}


def wallcrossing_betti(rays, H, c1, c2):
    """P_t(M) by Ellingsrud-Goettsche wall-crossing from an empty chamber
    (rigid_walls.poincare_M), as [b0, b2, ...]; None if it does not apply (no
    ruling with odd c1.F, c1.H even, or numpy missing).

    It uses neither the fixed points nor Ext^1 nor the polygon spaces, so
    agreement with `assemble` is a real check of the whole pipeline."""
    from betti_general import normalize_rays
    from effective_bound import check_input, intersection_matrix
    if check_input(rays, H, c1) % 2 == 0:
        return None
    import numpy as np
    import rigid_walls as rw
    M = intersection_matrix(normalize_rays([tuple(r) for r in rays]))
    n = len(rays)
    k = n - 2
    full = [0, 0] + list(c1)
    disc = 4 * c2 - sum(full[i] * full[j] * M[i][j]
                        for i in range(n) for j in range(n))
    if disc < 3:                      # dim M = disc - 3 < 0 y M es liso: vacio
        return []
    S = rw.Surface([M[i][i] for i in range(n)])
    eps = tuple(x % 2 for x in c1)
    fs = rw.anchors_for(S, eps)
    if not fs:
        return None
    ell = np.array([sum(H[j] * M[i + 2][j + 2] for j in range(k))
                    for i in range(k)])
    P, _walls, on_wall = rw.poincare_M(S, ell, eps, disc,
                                     S.fibrations[fs[0]][1])
    if on_wall:
        return None
    P = [int(x) for x in P]
    while P and P[-1] == 0:
        P.pop()
    return P


def check_line(rays, H, c1, c2, betti, lang="es"):
    """One line comparing `betti` ({2i: b} or [b0, b2, ...]) with the
    wall-crossing value."""
    es = lang == "es"
    try:
        W = wallcrossing_betti(rays, H, c1, c2)
    except Exception as exc:                                  # noqa: BLE001
        return (f"[contraste] no disponible ({type(exc).__name__}: {exc})" if es
                else f"[check] not available ({type(exc).__name__}: {exc})")
    if W is None:
        return ("[contraste] no aplica: no hay reglado con c1.F impar" if es
                else "[check] not applicable: no ruling with c1.F odd")
    b = ({2 * i: c for i, c in enumerate(betti) if c}
         if not isinstance(betti, dict) else {i: c for i, c in betti.items() if c})
    if b == betti_dict(W):
        return ("[contraste] OK: coincide con el cruce de paredes, un cálculo "
                "independiente" if es else
                "[check] OK: agrees with wall-crossing, an independent method")
    return ((f"[contraste] *** DISCREPA ***: el cruce de paredes da {_fmt(W)}")
            if es else f"[check] *** MISMATCH ***: wall-crossing gives {_fmt(W)}")


def assemble(rays, H, c1, c2, max_delta=4, verbose=True, mode=None, md_max=14):
    """mode=None: one fixed max_delta.  Otherwise "bound", "converge" or
    "fixed" (see effective_bound.py), and the stop line is printed."""
    from loci_cache import get_loci, get_loci_mode   # avoids an import cycle
    HD = HD_of(rays, H)
    d = (get_loci(rays, H, c1, c2, max_delta, verbose=verbose)
         if mode is None else
         get_loci_mode(rays, H, c1, c2, mode, max_delta, md_max, verbose))
    layers, exp_dim = d["layers"], d["exp_dim"]
    P, comps, isolated, skipped = assemble_layers(layers, HD)

    if verbose:
        raw = raw_from_layers(layers)
        print(f"\ndim M = {exp_dim}   loci = {d['total']}")
        print(f"  isolated points (n_0=0)      : {isolated}")
        print(f"  generic strata -> components : {len(comps)}")
        print(f"  boundary strata skipped      : {skipped}")
        for (dd, npl, nz, nb, w, how, pat) in comps:
            print(f"    comp: d={dd} n+={npl} dim={nz} blocks={nb} w={list(w)}  [{how}]  {pat}")
        print(f"\n  RAW (old, over-counts) P_t = {_fmt(raw)}"
              f"   chi={sum(raw)}  palindromic={_pal(raw)}")
        print(f"  BB-ASSEMBLED          P_t = {_fmt(P)}"
              f"   chi={sum(P)}  palindromic={_pal(P)}")
        if "stop" in d:
            from effective_bound import stop_line
            print("  " + stop_line(d["stop"]))
            if not d["stop"]["even"]:
                print("  " + check_line(rays, H, c1, c2, P))
    return P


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
    fx, i = [], 0
    while i < len(argv):
        if argv[i] in ("--c1", "--H") and i + 1 < len(argv):
            fx.append(f"{argv[i]}={argv[i+1]}"); i += 2
        else:
            fx.append(argv[i]); i += 1
    a = ap.parse_args(fx)
    rays = [(int(x), int(y)) for x, y in re.findall(r"\((-?\d+),\s*(-?\d+)\)", a.rays)]
    from effective_bound import cli_check
    cli_check(rays, [int(x) for x in a.H.split(",")],
              [int(x) for x in a.c1.split(",")])
    mode, md = resolve_mode(a)
    assemble(rays, [int(x) for x in a.H.split(",")],
             [int(x) for x in a.c1.split(",")], a.c2, md, mode=mode,
             md_max=a.md_max)
