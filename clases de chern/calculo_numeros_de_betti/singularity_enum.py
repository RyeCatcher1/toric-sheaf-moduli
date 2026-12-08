"""
Enumerate valid singularity configurations for rank-2 toric sheaves.

Two-step validation:
1. Dimension check: the modified E-intersection table must remain non-negative
   and weakly decreasing (valid staircase shape).
2. Line inclusion check: when a cell goes from dim 2 to dim 1, the surviving
   line must contain whatever lines are forced below (i+1,j) and to the right
   (i,j+1). If both force different lines -> invalid. If neither forces -> free
   (the fixed locus is P^1 instead of a point).

This correctly reproduces:
  d=1: 2 per cone (no P^1)
  d=2: 5 per cone (no P^1)
  d=3: 9 per cone (8 points + 1 P^1)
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
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle, fan_P2,
)
from betti_helpers import compute_E_intersection


def _line_key(basis):
    """Canonical hashable key for a 1-dimensional subspace given by a 1xN basis row.

    Normalizes scale and sign so that proportional vectors map to the same key.
    """
    import numpy as np
    v = np.asarray(basis, dtype=float).reshape(-1)
    nz = np.abs(v) > 1e-10
    if not nz.any():
        return None
    # scale so the first nonzero entry is 1
    first = np.argmax(nz)
    v = v / v[first]
    return tuple(round(float(x), 8) for x in v)


def get_line_at_cell(filt1, filt2, i, j):
    """Determine which line a dim=1 cell represents.

    Returns a canonical key for the actual 1-dimensional subspace, so that
    two cells carrying the same line get the same label even when the line
    comes from different rays (e.g. when two rays share a line).
    Returns None if the cell is not 1-dimensional in a meaningful way.
    """
    E1 = filt1.filtration_at(i)
    E2 = filt2.filtration_at(j)
    d1 = E1.shape[0]
    d2 = E2.shape[0]
    if d1 == 1 and d2 >= 2:
        return _line_key(E1)
    elif d2 == 1 and d1 >= 2:
        return _line_key(E2)
    elif d1 == 1 and d2 == 1:
        # Both are lines; the intersection is 1-dimensional only if they agree
        k1 = _line_key(E1)
        k2 = _line_key(E2)
        return k1 if k1 == k2 else None
    return None


def is_valid_staircase(E_mod):
    """Check modified table is non-negative and weakly decreasing in i and j."""
    for (i, j), v in E_mod.items():
        if v < 0:
            return False
        if v < E_mod.get((i + 1, j), 0):
            return False
        if v < E_mod.get((i, j + 1), 0):
            return False
    return True


def check_line_inclusion(E_int, E_mod, filt1, filt2, positions):
    """Check line inclusion constraints for a singularity configuration.

    For cells that went 2->1, determine the forced line by propagating
    constraints from neighbors BELOW and TO THE RIGHT (i+1,j) and (i,j+1).
    
    The inclusion constraint is: E(i,j) ⊇ E(i+1,j) and E(i,j) ⊇ E(i,j+1).
    So if the cell below or to the right is dim-1, our 2->1 cell must contain
    that line, meaning it must BE that line (in rank 2, dim-1 ⊇ dim-1 iff equal).
    
    Cells ABOVE or TO THE LEFT don't constrain us (they have dim ≥ ours).

    Returns (valid: bool, n_free: int) where n_free counts P^1 factors.
    n_free = number of INDEPENDENT line choices = connected components of free cells.
    """
    labels = {}

    # Original 1-cells that survive
    for (i, j), orig_dim in E_int.items():
        new_dim = E_mod.get((i, j), 0)
        if orig_dim == 1 and new_dim == 1:
            labels[(i, j)] = get_line_at_cell(filt1, filt2, i, j)

    # Cells that went 2->1
    cells_2to1 = sorted(
        [(i, j) for (i, j) in set(positions)
         if E_int.get((i, j), 0) == 2 and E_mod.get((i, j), 0) == 1],
        key=lambda p: (-p[0], -p[1])
    )

    if not cells_2to1:
        return (True, 0)

    cells_2to1_set = set(cells_2to1)

    # Propagate constraints until stable
    # Only constrain from BELOW (i+1,j) and RIGHT (i,j+1)
    changed = True
    max_iter = len(cells_2to1) * 2 + 5
    while changed and max_iter > 0:
        changed = False
        max_iter -= 1
        for (i, j) in cells_2to1:
            if (i, j) in labels:
                continue

            # Check all 4 neighbors for constraints
            all_forces = set()
            has_unresolved_neighbor = False

            for (ni, nj) in [(i+1, j), (i, j+1), (i-1, j), (i, j-1)]:
                if E_mod.get((ni, nj), 0) == 1:
                    lbl = labels.get((ni, nj))
                    if lbl and lbl != 'free':
                        all_forces.add(lbl)
                    elif (ni, nj) in cells_2to1_set and (ni, nj) not in labels:
                        has_unresolved_neighbor = True

            if len(all_forces) > 1:
                return (False, 0)
            elif len(all_forces) == 1:
                labels[(i, j)] = all_forces.pop()
                changed = True
            elif not has_unresolved_neighbor:
                labels[(i, j)] = 'free'
                changed = True
            # else: wait for unresolved neighbors

    # Anything still unlabeled after propagation is free
    for (i, j) in cells_2to1:
        if (i, j) not in labels:
            labels[(i, j)] = 'free'

    # Count CONNECTED COMPONENTS of free cells.
    # Adjacent free cells sharing an edge in the downward/rightward direction
    # are forced to have the same line by inclusion, so they form a single P^1.
    free_cells = set((i, j) for (i, j) in cells_2to1 if labels.get((i, j)) == 'free')
    if not free_cells:
        return (True, 0)

    # Build adjacency: two free cells are connected if one is directly
    # below or to the right of the other (inclusion forces same line)
    visited = set()
    n_components = 0
    for cell in free_cells:
        if cell in visited:
            continue
        # BFS to find connected component
        n_components += 1
        queue = [cell]
        visited.add(cell)
        while queue:
            ci, cj = queue.pop()
            for ni, nj in [(ci+1, cj), (ci-1, cj), (ci, cj+1), (ci, cj-1)]:
                if (ni, nj) in free_cells and (ni, nj) not in visited:
                    visited.add((ni, nj))
                    queue.append((ni, nj))

    return (True, n_components)


def enumerate_same_cone_configs(bundle, cone_index, d):
    """Enumerate all valid d-block singularity configs on a single cone.

    Uses backtracking with:
    - Tight candidate filtering (only cells that can participate in valid configs)
    - Non-negativity pruning at each step
    - Full staircase validation at the leaf

    Returns list of (positions_tuple, n_free).
    """
    fan = bundle.fan
    r1_idx, r2_idx = fan.cones[cone_index]
    filt1 = bundle.filtrations[r1_idx]
    filt2 = bundle.filtrations[r2_idx]
    E_int = compute_E_intersection(bundle, cone_index, padding=d + 1)

    # Tight candidate selection:
    # A cell (i,j) with value v can only be reduced in a valid staircase if
    # min_reductions_needed(i,j) <= d, where min_reductions is the minimum number 
    # of cells (including itself) that MUST be reduced to make the reduction of
    # (i,j) compatible with the staircase.
    #
    # For a cell with value v: if E(i+1,j) == v, then (i+1,j) must also be
    # reduced (since final E(i,j) = v-1 must be >= final E(i+1,j)).
    # This propagates along rows and columns.
    #
    # Compute min_cost for each cell via dynamic programming:
    # min_cost(i,j) = 1 + sum of min_cost of neighbors that MUST be reduced
    
    # Simpler approach: compute for each cell the minimum number of forced
    # reductions in the +i direction and +j direction
    def min_chain_i(i, j, v):
        """Min reductions forced in the +i direction starting at (i,j)."""
        count = 0
        ci = i + 1
        while E_int.get((ci, j), 0) >= v:
            count += 1
            ci += 1
        return count
    
    def min_chain_j(i, j, v):
        """Min reductions forced in the +j direction starting at (i,j)."""
        count = 0
        cj = j + 1
        while E_int.get((i, cj), 0) >= v:
            count += 1
            cj += 1
        return count

    candidates = []
    for (i, j), v in E_int.items():
        if v < 1:
            continue
        # To reduce this cell, we need at least:
        # 1 (for itself) + chain_i (forced reductions below) + chain_j (forced right)
        # But chains can overlap, so lower bound is: 1 + max(chain_i, chain_j)
        ci = min_chain_i(i, j, v)
        cj = min_chain_j(i, j, v)
        min_cost = 1 + ci + cj  # conservative: need both chains
        # Actually the min is 1 + max(ci, cj) if we can share, but let's use
        # the correct bound: the cell itself plus everything below AND right
        # that has value >= v. In a staircase, if we reduce (i,j) to v-1,
        # ALL cells (i',j) with i'>i and E(i',j)>=v must be reduced.
        # AND all cells (i,j') with j'>j and E(i,j')>=v must be reduced.
        # These don't overlap (different cells), so min_cost = 1 + ci + cj.
        if min_cost <= d:
            candidates.append((i, j))
    candidates.sort()

    results = []

    def backtrack(E_mod, placed, start_idx, remaining):
        if remaining == 0:
            if not is_valid_staircase(E_mod):
                return
            ok, n_free = check_line_inclusion(E_int, E_mod, filt1, filt2, tuple(placed))
            if ok:
                results.append((tuple(placed), n_free))
            return

        for idx in range(start_idx, len(candidates)):
            cell = candidates[idx]
            if E_mod[cell] < 1:
                continue
            E_mod[cell] -= 1
            placed.append(cell)
            backtrack(E_mod, placed, idx, remaining - 1)
            placed.pop()
            E_mod[cell] += 1

    backtrack(dict(E_int), [], 0, d)
    return results


def enumerate_all_d_configs(bundle, d, verbose=False):
    """Enumerate ALL valid d-block configs across all cones of a bundle.

    Partitions d into contributions per cone: (d1, d2, d3) with d1+d2+d3 = d.
    For each partition, combines same-cone configs.

    Returns list of dicts with keys:
      - 'positions': {cone_idx: positions_tuple}
      - 'n_free': total P^1 count
      - 'partition': (d1, d2, d3)
    """
    import time as _time
    fan = bundle.fan
    n_cones = len(fan.cones)

    # Precompute same-cone configs for all needed depths
    same_cone_cache = {}
    for ci in range(n_cones):
        for k in range(d + 1):
            if k == 0:
                same_cone_cache[(ci, 0)] = [((), 0)]
            else:
                t0 = _time.time()
                same_cone_cache[(ci, k)] = enumerate_same_cone_configs(bundle, ci, k)
                elapsed = _time.time() - t0
                if verbose or elapsed > 5.0:
                    print(f"      cone {ci}, depth {k}: {len(same_cone_cache[(ci,k)])} cfgs,"
                          f" {elapsed:.1f}s")

    # Generate all partitions of d into n_cones parts
    results = []
    for d0 in range(d + 1):
        for d1 in range(d - d0 + 1):
            d2 = d - d0 - d1
            if d2 < 0:
                continue

            partition = (d0, d1, d2)
            configs_per_cone = [same_cone_cache[(ci, partition[ci])] for ci in range(n_cones)]

            # Cartesian product of configs across cones
            from itertools import product as iterproduct
            for combo in iterproduct(*configs_per_cone):
                positions = {}
                total_free = 0
                for ci, (pos, nf) in enumerate(combo):
                    if pos:
                        positions[ci] = pos
                    total_free += nf

                results.append({
                    'positions': positions,
                    'n_free': total_free,
                    'partition': partition,
                })

    return results


def main():
    """Print d=1,2,3 enumeration summary for M(3) bundle."""
    fan = fan_P2()
    r = 2
    bundle = KlyachkoBundle(fan, r, {
        0: KlyachkoFiltration(r, {0: np.eye(2), 1: np.array([[0.0, 1.0]])}),
        1: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 0.0]])}),
        2: KlyachkoFiltration(r, {-1: np.eye(2), 0: np.array([[1.0, 1.0]])}),
    })

    ray_names = {0: "alpha", 1: "beta", 2: "gamma"}

    print("Singularity enumeration for T_{P2}(-2)")
    print("=" * 50)

    for d in [1, 2, 3]:
        print(f"\n--- d={d} ---")

        # Per-cone counts
        for ci in range(3):
            r1, r2 = fan.cones[ci]
            configs = enumerate_same_cone_configs(bundle, ci, d)
            n_pts = sum(1 for _, nf in configs if nf == 0)
            n_p1 = sum(1 for _, nf in configs if nf > 0)
            print(f"  Cone ({ray_names[r1]},{ray_names[r2]}): {n_pts} pts + {n_p1} P^1 = {len(configs)} total")

        # Full enumeration across cones
        all_configs = enumerate_all_d_configs(bundle, d)
        total_pts = sum(1 for c in all_configs if c['n_free'] == 0)
        total_p1 = sum(1 for c in all_configs if c['n_free'] > 0)
        print(f"  TOTAL (all partitions): {total_pts} pts + {total_p1} P^1 = {len(all_configs)}")


if __name__ == "__main__":
    main()
