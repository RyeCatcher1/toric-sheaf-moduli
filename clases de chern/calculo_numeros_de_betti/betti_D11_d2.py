"""
Compute d=2 singular sheaves for M(11) from the single M(3) vector bundle T_{P2}(-2).

A d=2 singularity removes 2 total from E-intersection tables.
Options per cone (5 each):
  - Upper corner + 1 step left (horizontal)
  - Upper corner + 1 step down (vertical)
  - Lower corner + 1 step right (horizontal)
  - Lower corner + 1 step up (vertical)
  - Both corners
Cross-cone (12): pick one valid d=1 corner from each of 2 different cones.

Total: 5*3 + 12 = 27 sheaves.
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys
import os
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2,
)
from betti_helpers import (
    compute_weights_from_action, compute_E_intersection,
    m_from_E_intersection, compute_ext1, classify_weights,
    find_valid_singularities, introduce_singularity,
    compute_E_contribution_from_m, find_opposite_ray,
    format_laurent_poly,
)

RAY_NAMES = {0: "alpha", 1: "beta", 2: "gamma"}
ACTION_MATRIX = np.array([[1, 0, 0], [0, 1, 0]])


def bundle_M3():
    """T_{P2}(-2): the unique VB in M(3)."""
    fan = fan_P2()
    r = 2
    return KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0.0, 1.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 1.0]])}),
    })


def find_d2_same_cone_configs(E_int):
    """Find the 5 valid d=2 configurations on a single cone.

    For each corner (where E=1, E(i+1,j)=0, E(i,j+1)=0):
      - Horizontal extension: reduce also at (i, j-1) if valid
      - Vertical extension: reduce also at (i-1, j) if valid

    A position is valid for extension if E >= 1 there AND it's not itself
    an exposed corner (i.e., it has E(i+1,j)>0 OR E(i,j+1)>0).

    Plus: both corners simultaneously.

    Returns list of (name, [list of points to reduce]).
    """
    corners = find_valid_singularities(E_int)
    if len(corners) != 2:
        return []

    def is_valid_extension(pt):
        """Extension target must have E>=1 (going toward interior from corner)."""
        return E_int.get(pt, 0) >= 1

    corners_set = set(corners)

    configs = []

    for corner in corners:
        i0, j0 = corner

        # Up extension: (i0-1, j0) — toward interior
        u_ext = (i0 - 1, j0)
        if is_valid_extension(u_ext):
            configs.append((f"corner({i0},{j0})+up({u_ext[0]},{u_ext[1]})", [corner, u_ext]))

        # Left extension: (i0, j0-1) — toward interior
        l_ext = (i0, j0 - 1)
        if is_valid_extension(l_ext):
            configs.append((f"corner({i0},{j0})+left({l_ext[0]},{l_ext[1]})", [corner, l_ext]))

    # Both corners
    configs.append((f"both_corners({corners[0]},{corners[1]})", [corners[0], corners[1]]))

    return configs


def find_d2_cross_cone_configs(base_E_ints, fan):
    """Find all d=2 configs that use one singularity from each of 2 different cones.

    Returns list of (name, {cone_idx: [(i,j)]}) dicts.
    """
    # Get valid d=1 positions for each cone
    valid_per_cone = {}
    for ci in range(len(fan.cones)):
        valid_per_cone[ci] = find_valid_singularities(base_E_ints[ci])

    configs = []
    # All pairs of different cones
    for ci1 in range(len(fan.cones)):
        for ci2 in range(ci1 + 1, len(fan.cones)):
            r1a, r1b = fan.cones[ci1]
            r2a, r2b = fan.cones[ci2]
            for pt1 in valid_per_cone[ci1]:
                for pt2 in valid_per_cone[ci2]:
                    name = (f"({RAY_NAMES[r1a]},{RAY_NAMES[r1b]}):{pt1}"
                            f"+({RAY_NAMES[r2a]},{RAY_NAMES[r2b]}):{pt2}")
                    configs.append((name, {ci1: [pt1], ci2: [pt2]}))

    return configs


def apply_d2_same_cone(base_E_ints, cone_idx, points):
    """Apply d=2 singularity: reduce at each point on the given cone."""
    E_ints_mod = {}
    for ci in range(len(base_E_ints)):
        if ci == cone_idx:
            E_mod = dict(base_E_ints[ci])
            for pt in points:
                E_mod[pt] = E_mod.get(pt, 0) - 1
            E_ints_mod[ci] = E_mod
        else:
            E_ints_mod[ci] = dict(base_E_ints[ci])
    return E_ints_mod


def apply_d2_cross_cone(base_E_ints, cone_points_dict):
    """Apply d=2 singularity across cones: reduce at specified points per cone."""
    E_ints_mod = {}
    for ci in range(len(base_E_ints)):
        E_mod = dict(base_E_ints[ci])
        if ci in cone_points_dict:
            for pt in cone_points_dict[ci]:
                E_mod[pt] = E_mod.get(pt, 0) - 1
        E_ints_mod[ci] = E_mod
    return E_ints_mod


def main():
    t_total = time.time()

    fan = fan_P2()
    weights = compute_weights_from_action(fan, ACTION_MATRIX)
    bundle = bundle_M3()

    # Compute base E-intersections
    t0 = time.time()
    base_E_ints = {ci: compute_E_intersection(bundle, ci) for ci in range(3)}
    print(f"Base E-intersection computation: {time.time()-t0:.3f}s")

    # Find all d=2 configs
    t0 = time.time()

    # Same-cone configs
    same_cone_configs = []
    for ci in range(3):
        configs = find_d2_same_cone_configs(base_E_ints[ci])
        for name, points in configs:
            r1, r2 = fan.cones[ci]
            full_name = f"({RAY_NAMES[r1]},{RAY_NAMES[r2]}):{name}"
            same_cone_configs.append((full_name, ci, points))

    # Cross-cone configs
    cross_configs = find_d2_cross_cone_configs(base_E_ints, fan)

    print(f"Config enumeration: {time.time()-t0:.3f}s")
    print(f"  Same-cone configs: {len(same_cone_configs)}")
    print(f"  Cross-cone configs: {len(cross_configs)}")
    print(f"  Total d=2 configs: {len(same_cone_configs) + len(cross_configs)}")

    # Compute Ext1 for each
    results = []

    print(f"\n{'='*60}")
    print(f"  SAME-CONE d=2 singularities")
    print(f"{'='*60}")

    t0 = time.time()
    for name, ci, points in same_cone_configs:
        E_ints_mod = apply_d2_same_cone(base_E_ints, ci, points)
        m_dicts = {c: m_from_E_intersection(E_ints_mod[c]) for c in range(3)}
        ext1_expr, t_vars = compute_ext1(bundle, weights, m_dicts=m_dicts)
        if ext1_expr != 0:
            wclass = classify_weights(ext1_expr, t_vars)
            n_i = wclass['n_i']
        else:
            n_i = 0
        results.append({"name": name, "n_i": n_i, "ext1": str(ext1_expr)})
        print(f"  {name:50s}  n_i={n_i}")
    print(f"  Time: {time.time()-t0:.3f}s")

    print(f"\n{'='*60}")
    print(f"  CROSS-CONE d=2 singularities")
    print(f"{'='*60}")

    t0 = time.time()
    for name, cone_pts in cross_configs:
        E_ints_mod = apply_d2_cross_cone(base_E_ints, cone_pts)
        m_dicts = {c: m_from_E_intersection(E_ints_mod[c]) for c in range(3)}
        ext1_expr, t_vars = compute_ext1(bundle, weights, m_dicts=m_dicts)
        if ext1_expr != 0:
            wclass = classify_weights(ext1_expr, t_vars)
            n_i = wclass['n_i']
        else:
            n_i = 0
        results.append({"name": name, "n_i": n_i, "ext1": str(ext1_expr)})
        print(f"  {name:50s}  n_i={n_i}")
    print(f"  Time: {time.time()-t0:.3f}s")

    # Summary
    all_n_i_d2 = [r['n_i'] for r in results]

    print(f"\n{'='*60}")
    print(f"  d=2 SUMMARY ({len(results)} sheaves)")
    print(f"{'='*60}")
    print(f"  n_i values: {sorted(all_n_i_d2)}")

    # Full M(11) Betti computation
    # VBs: n_i = 3, 6, 4
    # d=1 (18 sheaves): from previous run
    d1_n_i = [4, 4, 3, 3, 1, 2, 7, 6, 5, 5, 4, 3, 5, 5, 4, 4, 3, 2]
    vb_n_i = [3, 6, 4]

    all_n_i = vb_n_i + d1_n_i + all_n_i_d2
    print(f"\n  ALL fixed points in M(11): {len(all_n_i)}")
    print(f"    3 VBs: {vb_n_i}")
    print(f"    18 d=1: {sorted(d1_n_i)}")
    print(f"    {len(all_n_i_d2)} d=2: {sorted(all_n_i_d2)}")

    max_n = max(all_n_i)
    print(f"\n  Betti numbers of M(11):")
    betti = {}
    for p in range(max_n + 1):
        count = all_n_i.count(p)
        if count > 0:
            betti[2 * p] = count
            print(f"    b_{2*p} = {count}")

    poincare_terms = []
    for k in sorted(betti.keys()):
        if betti[k] == 1:
            poincare_terms.append(f"t^{k}" if k > 0 else "1")
        else:
            poincare_terms.append(f"{betti[k]}t^{k}" if k > 0 else str(betti[k]))
    print(f"\n  P_t(M(11)) = {' + '.join(poincare_terms)}")
    print(f"  chi(M(11)) = {sum(betti.values())}")

    print(f"\n  Total computation time: {time.time()-t_total:.3f}s")

    return results


if __name__ == "__main__":
    main()
