"""
Search for rank-2 toric vector bundles E on P^1 x P^1 with:
  c_1(E) = l  (i.e., c1·H1 = 1, c1·H2 = 0)
  c_2(E) = 3  (coefficient of H1*H2)

such that NO toric line subbundle O_X(D) ⊂ E satisfies 2*D·H >= c_1(E)·H,
where H = a*l + b*m is ample (a,b > 0).

The filtrations for a rank-2 bundle on P^1xP^1 are specified by:
  - For each ray rho: jump indices (i_rho, i'_rho) with i_rho <= i'_rho
  - When i_rho < i'_rho: a 1-dim subspace L_rho in C^2 (the intermediate step)
  - When i_rho = i'_rho: the filtration jumps V -> 0 directly (no intermediate)

Line subbundle O_X(D) ⊂ E with line L ⊂ C^2:
  For each ray rho, m_rho = max{i : L ⊆ E^rho(i)}.
  - If L = L_rho (the intermediate subspace): m_rho = i'_rho
  - If L ≠ L_rho (or i_rho = i'_rho): m_rho = i_rho
  The divisor class: D·H1 = m_f + m_{-f}, D·H2 = m_s + m_{-s}.
  Destabilizing condition: 2*(b*(m_f + m_{-f}) + a*(m_s + m_{-s})) >= b.

We parametrize the 1-dim subspaces appearing in filtrations as elements of P^1.
The candidate lines L for subbundles are:
  1. Each distinct subspace appearing in some filtration
  2. A "generic" line (not equal to any filtration subspace)
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import sys
import argparse
from itertools import product as iprod

# ─────────────────────────────────────────────────────────────────────────────
# Chern class computation (simplified for rank 2, all intermediate subspaces
# can be arbitrary lines in C^2)
# ─────────────────────────────────────────────────────────────────────────────

def dim_at(i, low, high):
    """Dimension of E^rho(i): 2 if i<=low, 1 if low<i<=high, 0 if i>high."""
    if i <= low:
        return 2
    elif i <= high:
        return 1
    else:
        return 0

def compute_m_same_subspace(i, j, low1, high1, low2, high2):
    """m_sigma(i,j) when both rays of the cone have the SAME intermediate subspace.
    
    Intersection dimensions:
      dim(E^rho1(i) ∩ E^rho2(j)):
        V ∩ V = 2, V ∩ L = 1, L ∩ V = 1, L ∩ L = 1 (same L!), else 0
    """
    d1 = dim_at(i, low1, high1)
    d2 = dim_at(j, low2, high2)
    if d1 == 0 or d2 == 0:
        num = 0
    elif d1 == 2 and d2 == 2:
        num = 2
    else:
        num = 1  # at least one is L, same subspace

    # denominator: dim(E^rho1(i+1)∩E^rho2(j) + E^rho1(i)∩E^rho2(j+1))
    d1a = dim_at(i+1, low1, high1)
    d2a = dim_at(j, low2, high2)
    if d1a == 0 or d2a == 0:
        int1 = 0
    elif d1a == 2 and d2a == 2:
        int1 = 2
    else:
        int1 = 1

    d1b = dim_at(i, low1, high1)
    d2b = dim_at(j+1, low2, high2)
    if d1b == 0 or d2b == 0:
        int2 = 0
    elif d1b == 2 and d2b == 2:
        int2 = 2
    else:
        int2 = 1

    # sum of subspaces (both contained in the numerator space)
    # if both are L (dim 1, same subspace), sum is L (dim 1)
    # if one is V (dim 2), sum is V (dim 2)
    # if one is L and other is 0, sum is L (dim 1)
    if int1 == 0 and int2 == 0:
        den = 0
    elif int1 == 2 or int2 == 2:
        den = 2
    else:
        # both are <= 1, and same subspace L, so sum is still L
        den = max(int1, int2)  # 0 or 1

    return max(0, num - den)

def compute_m_diff_subspace(i, j, low1, high1, low2, high2):
    """m_sigma(i,j) when the two rays have DIFFERENT intermediate subspaces.
    
    Now L1 ≠ L2, so L1 ∩ L2 = 0.
    Intersection dimensions:
      V ∩ V = 2, V ∩ L2 = 1 (=L2), L1 ∩ V = 1 (=L1), L1 ∩ L2 = 0
    """
    d1 = dim_at(i, low1, high1)
    d2 = dim_at(j, low2, high2)
    if d1 == 0 or d2 == 0:
        num = 0
    elif d1 == 2 and d2 == 2:
        num = 2
    elif d1 == 2 and d2 == 1:
        num = 1  # V ∩ L2 = L2
    elif d1 == 1 and d2 == 2:
        num = 1  # L1 ∩ V = L1
    else:
        num = 0  # L1 ∩ L2 = 0 (different subspaces)

    if num == 0:
        return 0

    # Same for denominator terms
    d1a = dim_at(i+1, low1, high1)
    d2a = dim_at(j, low2, high2)
    if d1a == 0 or d2a == 0:
        int1 = 0
    elif d1a == 2 and d2a == 2:
        int1 = 2
    elif d1a == 2 and d2a == 1:
        int1 = 1  # L2
    elif d1a == 1 and d2a == 2:
        int1 = 1  # L1
    else:
        int1 = 0

    d1b = dim_at(i, low1, high1)
    d2b = dim_at(j+1, low2, high2)
    if d1b == 0 or d2b == 0:
        int2 = 0
    elif d1b == 2 and d2b == 2:
        int2 = 2
    elif d1b == 2 and d2b == 1:
        int2 = 1  # L2
    elif d1b == 1 and d2b == 2:
        int2 = 1  # L1
    else:
        int2 = 0

    # Sum of subspaces: now the subspaces in int1 and int2 might be DIFFERENT lines
    # int1 is either 0, L1, L2, or V; int2 is either 0, L1, L2, or V
    # We need to track which subspace each is to compute the sum correctly.
    # Let's track as (dim, "which"): 0, "L1", "L2", "V"
    
    def identify(da, db, low_a, high_a, low_b, high_b):
        """Identify which subspace E^rho1(da_idx) ∩ E^rho2(db_idx) is."""
        dim_a = dim_at(da, low_a, high_a)
        dim_b = dim_at(db, low_b, high_b)
        if dim_a == 0 or dim_b == 0:
            return (0, None)
        if dim_a == 2 and dim_b == 2:
            return (2, "V")
        if dim_a == 2 and dim_b == 1:
            return (1, "L2")
        if dim_a == 1 and dim_b == 2:
            return (1, "L1")
        return (0, None)  # L1 ∩ L2 = 0

    s1 = identify(i+1, j, low1, high1, low2, high2)
    s2 = identify(i, j+1, low1, high1, low2, high2)

    # Compute dim of sum
    if s1[0] == 0 and s2[0] == 0:
        den = 0
    elif s1[0] == 2 or s2[0] == 2:
        den = 2
    elif s1[0] == 0:
        den = s2[0]
    elif s2[0] == 0:
        den = s1[0]
    else:
        # both dim 1: check if same or different subspace
        if s1[1] == s2[1]:
            den = 1
        else:
            den = 2  # L1 + L2 = V
    
    return max(0, num - den)


def compute_chern(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces):
    """Compute (c1_H1, c1_H2, c2) for a rank-2 bundle on P^1xP^1.
    
    subspaces: dict mapping ray_index -> label of the 1-dim subspace
      ray 0: f, ray 1: -f, ray 2: s, ray 3: -s
      If i_rho == i'_rho, the subspace doesn't matter (no intermediate step).
    
    Returns (c1_H1, c1_H2, c2_H1H2) where c(E) = 1 + c1_H1*H1 + c1_H2*H2 + c2*H1H2.
    """
    # Cones: (f,s), (f,-s), (-f,s), (-f,-s)
    # ray indices: f=0, -f=1, s=2, -s=3
    cones_data = [
        (0, 2, i_f, i_pf, i_s, i_ps),
        (0, 3, i_f, i_pf, i_ms, i_pms),
        (1, 2, i_mf, i_pmf, i_s, i_ps),
        (1, 3, i_mf, i_pmf, i_ms, i_pms),
    ]
    
    # Truncated Chow ring: (1, c1_H1, c1_H2, c2_H1H2) with H1^2=H2^2=0
    r0, r1, r2, r12 = 1, 0, 0, 0
    
    def mult(r0, r1, r2, r12, fa, fb, f12):
        """Multiply (1, r1, r2, r12) by (1, fa, fb, f12) in truncated ring."""
        new_r12 = r12 + f12 + r1*fb + r2*fa
        new_r1 = r1 + fa
        new_r2 = r2 + fb
        return 1, new_r1, new_r2, new_r12
    
    # Cone contributions
    for (ray1, ray2, low1, high1, low2, high2) in cones_data:
        # Determine if same or different subspace
        # Only matters when both have intermediate steps (low < high)
        has_inter1 = (low1 < high1)
        has_inter2 = (low2 < high2)
        same_sub = True
        if has_inter1 and has_inter2:
            same_sub = (subspaces.get(ray1) == subspaces.get(ray2))
        
        for i in range(low1, high1 + 2):
            for j in range(low2, high2 + 2):
                if same_sub:
                    m = compute_m_same_subspace(i, j, low1, high1, low2, high2)
                else:
                    m = compute_m_diff_subspace(i, j, low1, high1, low2, high2)
                if m == 0:
                    continue
                # Factor (1 + i*D_ray1 + j*D_ray2)^m
                # D for rays 0,1 -> H1; rays 2,3 -> H2
                h1_coeff = i if ray1 in (0,1) else j
                h2_coeff = j if ray2 in (2,3) else i
                fa = m * h1_coeff
                fb = m * h2_coeff
                f12 = m * (m-1) * h1_coeff * h2_coeff
                r0, r1, r2, r12 = mult(r0, r1, r2, r12, fa, fb, f12)
    
    # Ray corrections: (1 + i*D_rho)^{-gr_dim}
    rays_info = [
        (0, i_f, i_pf, 1, 0),   # ray f -> H1
        (1, i_mf, i_pmf, 1, 0), # ray -f -> H1
        (2, i_s, i_ps, 0, 1),   # ray s -> H2
        (3, i_ms, i_pms, 0, 1), # ray -s -> H2
    ]
    
    for (ray_idx, low, high, h1c, h2c) in rays_info:
        if low == high:
            # Single jump of graded dim 2
            n = -2
            a_coeff = low * h1c
            b_coeff = low * h2c
            fa = n * a_coeff
            fb = n * b_coeff
            f12 = n * (n-1) * a_coeff * b_coeff
            r0, r1, r2, r12 = mult(r0, r1, r2, r12, fa, fb, f12)
        else:
            # Two jumps, each of graded dim 1
            for idx in [low, high]:
                n = -1
                a_coeff = idx * h1c
                b_coeff = idx * h2c
                fa = n * a_coeff
                fb = n * b_coeff
                f12 = n * (n-1) * a_coeff * b_coeff
                r0, r1, r2, r12 = mult(r0, r1, r2, r12, fa, fb, f12)
    
    return r1, r2, r12


# ─────────────────────────────────────────────────────────────────────────────
# Check destabilizing line subbundles
# ─────────────────────────────────────────────────────────────────────────────

def max_m_for_line(line_label, ray_idx, low, high, sub_label):
    """Max m_rho such that L ⊆ E^rho(m_rho).
    
    If L equals the intermediate subspace of this ray: m_rho = high (= i'_rho)
    Otherwise: m_rho = low (= i_rho), since for i > low, E^rho(i) = L_rho or 0,
               and L ≠ L_rho means L is not contained in E^rho(i) for i > low.
    Special case: if low == high, there's no intermediate, so m_rho = low for any L.
    """
    if low == high:
        return low
    if line_label == sub_label:
        return high
    else:
        return low

def has_destabilizing_subbundle(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
                                 subspaces, a, b, c1_h1, c1_h2):
    """Check if there exists a toric line subbundle O(D) ⊂ E with 2*D·H >= c1(E)·H.
    
    c1(E)·H = b*c1_h1 + a*c1_h2.
    D·H = b*(m_f + m_{-f}) + a*(m_s + m_{-s}).
    Condition: 2*(b*(m_f + m_{-f}) + a*(m_s + m_{-s})) >= b*c1_h1 + a*c1_h2.
    
    Candidate lines: each distinct subspace label in the filtrations, plus "generic".
    """
    # Collect distinct subspace labels that appear (only for rays with intermediate step)
    candidate_lines = set()
    ray_data = [
        (0, i_f, i_pf),
        (1, i_mf, i_pmf),
        (2, i_s, i_ps),
        (3, i_ms, i_pms),
    ]
    for (ray_idx, low, high) in ray_data:
        if low < high:
            candidate_lines.add(subspaces[ray_idx])
    
    # Add a "generic" line (not equal to any filtration subspace)
    candidate_lines.add("generic")
    
    threshold = b * c1_h1 + a * c1_h2  # c1(E)·H
    
    for L in candidate_lines:
        m_f = max_m_for_line(L, 0, i_f, i_pf, subspaces.get(0))
        m_mf = max_m_for_line(L, 1, i_mf, i_pmf, subspaces.get(1))
        m_s = max_m_for_line(L, 2, i_s, i_ps, subspaces.get(2))
        m_ms = max_m_for_line(L, 3, i_ms, i_pms, subspaces.get(3))
        
        dh = b * (m_f + m_mf) + a * (m_s + m_ms)
        if 2 * dh >= threshold:
            return True, L, (m_f, m_mf, m_s, m_ms), dh
    
    return False, None, None, None


# ─────────────────────────────────────────────────────────────────────────────
# Main search
# ─────────────────────────────────────────────────────────────────────────────

def check_all_ample(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces,
                    ab_pairs, c1_h1, c1_h2):
    """Check that no destabilizing subbundle exists for ALL given (a,b) pairs."""
    for (a, b) in ab_pairs:
        has_destab, _, _, _ = has_destabilizing_subbundle(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces, a, b,
            c1_h1, c1_h2)
        if has_destab:
            return False, (a, b)
    return True, None


def main():
    parser = argparse.ArgumentParser(
        description="Search for rank-2 toric bundles on P^1xP^1 with given c1, c2, "
                    "no destabilizing toric line subbundle.")
    parser.add_argument("a", type=int, help="coefficient a in H = a*l + b*m (a > 0)")
    parser.add_argument("b", type=int, help="coefficient b in H = a*l + b*m (b > 0)")
    parser.add_argument("--c1", type=int, nargs=2, default=[1, 0], metavar=("C1_H1", "C1_H2"),
                        help="target c1 as (c1·H1, c1·H2), default: 1 0")
    parser.add_argument("--c2", type=int, default=3,
                        help="target c2 (coefficient of H1*H2), default: 3")
    parser.add_argument("--range", type=int, default=6, help="search range for jump indices")
    parser.add_argument("--max-results", type=int, default=50, help="stop after this many results")
    parser.add_argument("--all-ab", action="store_true",
                        help="Check all ample H = a'l + b'm with 1<=a',b'<=5")
    args = parser.parse_args()
    
    a, b = args.a, args.b
    if a <= 0 or b <= 0:
        raise SystemExit("Error: need a > 0 and b > 0 for H to be ample.")
    
    target_c1_h1, target_c1_h2 = args.c1
    target_c2 = args.c2
    
    R = range(-args.range, args.range + 1)
    
    # We label subspaces by integers. For a rank-2 bundle, each ray's intermediate
    # subspace is some line in C^2. Two rays have "same" subspace if their labels match.
    # We enumerate all possible assignments of subspace labels to the 4 rays.
    # With 4 rays, the distinct configurations (up to relabeling) are determined by
    # the partition of {rays with intermediate step} into groups sharing the same line.
    # But since we want to be thorough, we just try all label assignments from a small set.
    # With at most 4 distinct subspaces possible, labels {0,1,2,3} suffice.
    # But many are equivalent by symmetry of C^2, so we can fix one and vary the rest.
    # Actually, what matters is only the equality pattern among the labels.
    # We enumerate all set partitions of the active rays.
    
    found = 0
    checked = 0
    
    # For efficiency: enumerate jump indices first, then subspace patterns
    print(f"Searching with H = {a}*l + {b}*m, range={args.range}")
    print(f"Looking for: c1=({target_c1_h1},{target_c1_h2}), c2={target_c2}, no destabilizing subbundle")
    print("=" * 70)
    
    for i_f in R:
      for i_pf in range(i_f, args.range + 1):
        for i_mf in R:
          i_pmf = target_c1_h1 - i_f - i_pf - i_mf  # c1·H1 constraint
          if i_pmf < i_mf:
            continue
          if i_pmf > args.range or i_pmf < -args.range:
            continue
          for i_s in R:
            for i_ps in range(i_s, args.range + 1):
              for i_ms in R:
                i_pms = target_c1_h2 - i_s - i_ps - i_ms  # c1·H2 constraint
                if i_pms < i_ms:
                  continue
                if i_pms > args.range or i_pms < -args.range:
                  continue
                
                # Now enumerate subspace configurations
                # Rays that have an intermediate step:
                active_rays = []
                if i_f < i_pf:
                    active_rays.append(0)
                if i_mf < i_pmf:
                    active_rays.append(1)
                if i_s < i_ps:
                    active_rays.append(2)
                if i_ms < i_pms:
                    active_rays.append(3)
                
                if len(active_rays) == 0:
                    # No intermediate subspaces, only one configuration
                    sub_configs = [{}]
                else:
                    # Generate all distinct equality patterns
                    # Use labels 0,1,2,3. Two configs are equivalent if they have
                    # the same equality pattern. We enumerate canonical forms.
                    sub_configs = list(generate_subspace_configs(active_rays))
                
                for subspaces in sub_configs:
                    checked += 1
                    c1h1, c1h2, c2 = compute_chern(
                        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
                    
                    if c1h1 != target_c1_h1 or c1h2 != target_c1_h2 or c2 != target_c2:
                        continue
                    
                    # Check destabilizing
                    if args.all_ab:
                        ab_pairs = [(aa, bb) for aa in range(1,6) for bb in range(1,6)]
                        stable_all, failed_ab = check_all_ample(
                            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
                            subspaces, ab_pairs, target_c1_h1, target_c1_h2)
                        has_destab = not stable_all
                    else:
                        has_destab, L, ms, dh = has_destabilizing_subbundle(
                            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
                            subspaces, a, b, target_c1_h1, target_c1_h2)
                    
                    if not has_destab:
                        found += 1
                        print(f"\n*** FOUND #{found} (no destabilizing subbundle!) ***")
                        print(f"  Jumps: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
                              f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms})")
                        print(f"  Subspaces: {subspaces}")
                        print(f"  Active rays: {active_rays}")
                        print(f"  c1=({c1h1},{c1h2}), c2={c2}")
                        # Show all candidate lines and their D·H
                        print(f"  Candidate lines checked:")
                        candidates = set()
                        for r_idx, low, high in [(0,i_f,i_pf),(1,i_mf,i_pmf),(2,i_s,i_ps),(3,i_ms,i_pms)]:
                            if low < high:
                                candidates.add(subspaces[r_idx])
                        candidates.add("generic")
                        threshold = b*target_c1_h1 + a*target_c1_h2
                        for cL in candidates:
                            mf = max_m_for_line(cL, 0, i_f, i_pf, subspaces.get(0))
                            mmf = max_m_for_line(cL, 1, i_mf, i_pmf, subspaces.get(1))
                            ms_val = max_m_for_line(cL, 2, i_s, i_ps, subspaces.get(2))
                            mms = max_m_for_line(cL, 3, i_ms, i_pms, subspaces.get(3))
                            dh_val = b*(mf+mmf) + a*(ms_val+mms)
                            print(f"    L={cL}: m=({mf},{mmf},{ms_val},{mms}), "
                                  f"D·H={dh_val}, 2*D·H={2*dh_val} vs {threshold}")
                        
                        if found >= args.max_results:
                            print(f"\nStopping after {found} results. ({checked} checked)")
                            sys.exit(0)
    
    if found == 0:
        print(f"\nNo solution found. ({checked} candidates checked)")
    else:
        print(f"\nTotal: {found} solutions found. ({checked} candidates checked)")


def generate_subspace_configs(active_rays):
    """Generate all distinct subspace label assignments for active rays.
    
    Two assignments are "distinct" if they differ in which rays share a subspace.
    We enumerate by canonical partition labeling.
    E.g., for active_rays = [0, 2, 3]:
      All same: {0:'A', 2:'A', 3:'A'}
      0 alone, 2&3 same: {0:'A', 2:'B', 3:'B'}
      2 alone, 0&3 same: {0:'A', 2:'B', 3:'A'}
      3 alone, 0&2 same: {0:'A', 2:'A', 3:'B'}
      All different: {0:'A', 2:'B', 3:'C'}
    """
    n = len(active_rays)
    if n == 0:
        yield {}
        return
    
    # Generate all set partitions via restricted growth strings
    for rgs in _restricted_growth_strings(n):
        config = {}
        for idx, label in enumerate(rgs):
            config[active_rays[idx]] = label
        yield config

def _restricted_growth_strings(n):
    """Generate all restricted growth strings of length n.
    These enumerate set partitions (equivalence classes of labelings)."""
    if n == 0:
        yield []
        return
    
    def _helper(current, max_so_far):
        if len(current) == n:
            yield list(current)
            return
        for val in range(max_so_far + 1):
            current.append(val)
            new_max = max(max_so_far, val + 1)
            yield from _helper(current, new_max)
            current.pop()
    
    yield from _helper([], 0)


if __name__ == "__main__":
    main()
