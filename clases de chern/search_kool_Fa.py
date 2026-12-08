"""
search_kool_Fa.py — Search for stable rank-2 toric vector bundles on F_a
using Kool's notation and GIT stability.

Fan of F_a:
  ρ1 = (1,0), ρ2 = (0,1), ρ3 = (-1,a), ρ4 = (0,-1)
  Cones: σ1=(ρ1,ρ2), σ2=(ρ2,ρ3), σ3=(ρ3,ρ4), σ4=(ρ4,ρ1)

Cohomology: H^2(F_a) = Z[E,F]/(E², F²+aEF)
  where E = D1 = D3, F = D2, D4 = D2 + aD3 = F + aE
  
Intersection: E² = 0, EF = 1, F² = -a
  (i.e., D1·D2 = D2·D3 = D3·D4 = D4·D1 = 1, all others 0)

Ample: H = αE + βF is ample iff β > 0 and α' := α - aβ > 0

First Chern class: c1 = f3·D3 + f4·D4 (the "interesting" cases)

Stability (rank 2, GIT): for each point P in {p_i(1)}:
  Σ_{i: p_i=P} Δ_i < (Σ Δ_i) / 2
"""

from __future__ import annotations
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import json, time
from fractions import Fraction
from itertools import product as iterproduct

import numpy as np

from toric_stability import Fan
from kool_bundle import KoolBundle, KoolFiltration


# --- Fan for F_a ---

def fan_Fa(a: int) -> Fan:
    """Fan for Hirzebruch surface F_a.
    
    Rays: ρ1=(1,0), ρ2=(0,1), ρ3=(-1,a), ρ4=(0,-1)
    Cones: (0,1), (1,2), (2,3), (3,0)  [counterclockwise]
    
    Pic basis: E, F where E=D1=D3, F=D2, D4=F+aE
    Intersection: E²=0, EF=1, F²=-a
    """
    rays = [(1, 0), (0, 1), (-1, a), (0, -1)]
    cones = [(0, 1), (1, 2), (2, 3), (3, 0)]
    pic_basis = ["E", "F"]
    
    # D1 = E, D2 = F, D3 = E, D4 = F + aE
    # In pic_basis [E, F]: D1 = (1,0), D2 = (0,1), D3 = (1,0), D4 = (a,1)
    ray_classes = {
        0: [(Fraction(1), 0)],                          # D1 = E
        1: [(Fraction(1), 1)],                          # D2 = F
        2: [(Fraction(1), 0)],                          # D3 = E
        3: [(Fraction(a), 0), (Fraction(1), 1)],        # D4 = aE + F
    }
    
    def intersect(d1: list[Fraction], d2: list[Fraction]) -> Fraction:
        """Intersection on F_a: E²=0, EF=1, F²=-a."""
        # d1 = (e1, f1), d2 = (e2, f2)
        # (e1·E + f1·F)·(e2·E + f2·F) = e1·e2·E² + (e1·f2+e2·f1)·EF + f1·f2·F²
        #                                = 0 + (e1·f2+e2·f1)·1 + f1·f2·(-a)
        return d1[0]*d2[1] + d1[1]*d2[0] - Fraction(a)*d1[1]*d2[1]
    
    return Fan(rays, cones, pic_basis, ray_classes, intersect)


# --- Chern class computation for rank 2 on F_a ---

def compute_c1_c2_kool_Fa(a: int, A_vals, deltas, pattern):
    """Compute c1, c2 for rank 2 on F_a.
    
    Parameters
    ----------
    a : int
        The Hirzebruch parameter.
    A_vals : tuple of 4 ints
        (A1, A2, A3, A4) starting indices.
    deltas : tuple of 4 ints
        (d1, d2, d3, d4) gap widths.
    pattern : str
        Incidence pattern for lines.
    
    Returns
    -------
    (c1_E, c1_F, c2) where c1 = c1_E·E + c1_F·F, c2 is integer.
    """
    A1, A2, A3, A4 = A_vals
    d1, d2, d3, d4 = deltas
    r = 2
    
    fan = fan_Fa(a)
    
    # ch1 = -Σ_i (2·A_i + Δ_i) · D_i (in pic_basis)
    # D1=(1,0), D2=(0,1), D3=(1,0), D4=(a,1)
    D_classes = [(1, 0), (0, 1), (1, 0), (a, 1)]
    
    ch1_E = Fraction(0)
    ch1_F = Fraction(0)
    for i, (de, df) in enumerate(D_classes):
        weight = 2 * [A1, A2, A3, A4][i] + [d1, d2, d3, d4][i]
        ch1_E -= weight * de
        ch1_F -= weight * df
    
    # ch2 = (1/2)(Σ A_i·D_i)² + (1/2)(Σ (A_i+D_i)·D_i)² - π_correction
    # Term 1: (1/2)(Σ A_i·D_i)²
    sum_A_E = sum(A_vals[i] * D_classes[i][0] for i in range(4))
    sum_A_F = sum(A_vals[i] * D_classes[i][1] for i in range(4))
    sum_A_div = [Fraction(sum_A_E), Fraction(sum_A_F)]
    term1 = Fraction(1, 2) * fan.intersect(sum_A_div, sum_A_div)
    
    # Term 2: (1/2)(Σ (A_i+Δ_i)·D_i)²
    sum_AD_E = sum((A_vals[i] + deltas[i]) * D_classes[i][0] for i in range(4))
    sum_AD_F = sum((A_vals[i] + deltas[i]) * D_classes[i][1] for i in range(4))
    sum_AD_div = [Fraction(sum_AD_E), Fraction(sum_AD_F)]
    term2 = Fraction(1, 2) * fan.intersect(sum_AD_div, sum_AD_div)
    
    # π-correction: for each cone, count blocked cells
    # Cones: (0,1), (1,2), (2,3), (3,0)
    cones = [(0, 1), (1, 2), (2, 3), (3, 0)]
    
    def same_line(i, j, pat):
        """Check if rays i and j have the same line in the given pattern."""
        if pat == "all_equal":
            return True
        elif pat == "all_distinct":
            return False
        else:
            # pat is a frozenset of groups, e.g. "groups_01_23" means {0,1} same and {2,3} same
            # For general patterns, decode from the pattern string
            # Pattern format: tuple of groups
            groups = pat
            for g in groups:
                if i in g and j in g:
                    return True
            return False
    
    pi_total = 0
    for (r1, r2) in cones:
        a1, a2 = A_vals[r1], A_vals[r2]
        dd1, dd2 = deltas[r1], deltas[r2]
        lines_eq = same_line(r1, r2, pattern)
        
        # When Δ=0: filtration jumps from 0 directly to C² (no intermediate)
        # E_ρ(λ) = 0 for λ < A, C² for λ ≥ A
        l1_range = range(a1 - 1, a1 + dd1 + 1)
        l2_range = range(a2 - 1, a2 + dd2 + 1)
        
        def chi_val(l1, l2):
            if dd1 == 0:
                d_r1 = 0 if l1 < a1 else 2
            else:
                if l1 < a1:
                    d_r1 = 0
                elif l1 < a1 + dd1:
                    d_r1 = 1
                else:
                    d_r1 = 2
            if dd2 == 0:
                d_r2 = 0 if l2 < a2 else 2
            else:
                if l2 < a2:
                    d_r2 = 0
                elif l2 < a2 + dd2:
                    d_r2 = 1
                else:
                    d_r2 = 2
            if d_r1 == 0 or d_r2 == 0:
                return 0
            if d_r1 == 2 and d_r2 == 2:
                return 2
            if d_r1 == 2:
                return d_r2
            if d_r2 == 2:
                return d_r1
            return 1 if lines_eq else 0
        
        for j in range(1, 3):
            for l1 in l1_range:
                for l2 in l2_range:
                    if chi_val(l1, l2) >= j:
                        continue
                    row_ok = any(chi_val(l1p, l2) >= j for l1p in l1_range if l1p >= l1)
                    if not row_ok:
                        continue
                    col_ok = any(chi_val(l1, l2p) >= j for l2p in l2_range if l2p >= l2)
                    if col_ok:
                        pi_total += 1
    
    ch2 = term1 + term2 - pi_total
    
    # c1 = ch1 (as divisor class)
    c1_E = ch1_E
    c1_F = ch1_F
    
    # c2 = (1/2)c1² - ch2
    c1_div = [c1_E, c1_F]
    c1_sq = fan.intersect(c1_div, c1_div)
    c2 = Fraction(1, 2) * c1_sq - ch2
    
    return c1_E, c1_F, c2


def is_stable_kool(deltas, pattern, h_weights=None):
    """GIT stability for rank 2: for each point P, 
    Σ_{i:p_i=P} h_i·Δ_i < (1/2)·Σ_i h_i·Δ_i.
    
    h_weights: list of H·D_i for each ray. If None, all 1.
    Rays with Δ_i = 0 have no line and don't participate.
    """
    if h_weights is None:
        h_weights = [1] * len(deltas)
    
    # Only rays with Δ_i > 0 participate
    active = [i for i in range(len(deltas)) if deltas[i] > 0]
    if len(active) == 0:
        return True  # No lines, trivially stable (direct sum of line bundles)
    
    weighted = [h_weights[i] * deltas[i] for i in range(len(deltas))]
    total = sum(weighted)
    
    if total == 0:
        return True
    
    if pattern == "all_equal":
        # All active lines equal — single point carries all active weight
        return 2 * sum(weighted[i] for i in active) < total
        # This is 2*total < total, always false if any active
        return False
    
    if pattern == "all_distinct":
        # Each active line is distinct
        return 2 * max(weighted[i] for i in active) < total
    
    # General: pattern is a tuple of frozensets (groups of equal lines)
    # Only check groups that contain active rays
    for group in pattern:
        active_in_group = [i for i in group if i in active]
        if not active_in_group:
            continue
        group_weight = sum(weighted[i] for i in active_in_group)
        if 2 * group_weight >= total:
            return False
    return True


def generate_patterns_4rays():
    """Generate all incidence patterns for 4 rays (rank 2, dim 1 subspaces).
    
    Patterns are set partitions of {0,1,2,3}:
    - all_distinct: {{0},{1},{2},{3}}
    - pairs: {{0,1},{2,3}}, {{0,2},{1,3}}, {{0,3},{1,2}}
    - triples: {{0,1,2},{3}}, {{0,1,3},{2}}, {{0,2,3},{1}}, {{1,2,3},{0}}
    - one pair + two singles: {{0,1},{2},{3}}, {{0,2},{1},{3}}, etc.
    - all_equal: {{0,1,2,3}}
    
    We represent each as a tuple of frozensets (the groups of equal rays).
    """
    patterns = []
    
    # All distinct
    patterns.append("all_distinct")
    
    # One pair, two singles (6 choices for the pair)
    for i in range(4):
        for j in range(i+1, 4):
            others = [k for k in range(4) if k != i and k != j]
            patterns.append((frozenset([i, j]), frozenset([others[0]]), frozenset([others[1]])))
    
    # Two pairs (3 choices)
    patterns.append((frozenset([0, 1]), frozenset([2, 3])))
    patterns.append((frozenset([0, 2]), frozenset([1, 3])))
    patterns.append((frozenset([0, 3]), frozenset([1, 2])))
    
    # Triple + single (4 choices)
    for i in range(4):
        triple = frozenset(j for j in range(4) if j != i)
        patterns.append((triple, frozenset([i])))
    
    # All equal
    patterns.append("all_equal")
    
    return patterns


def get_effective_patterns(active, all_patterns):
    """Return deduplicated patterns that only distinguish active rays.
    
    Two patterns are equivalent if they impose the same grouping on active rays.
    """
    if len(active) == 0:
        return ["all_distinct"]  # No lines, single trivial case
    
    if len(active) == 1:
        return ["all_distinct"]  # Single line, no grouping matters
    
    seen = set()
    result = []
    
    for pattern in all_patterns:
        # Compute the effective grouping: which active rays are in the same group?
        if pattern == "all_distinct":
            key = frozenset(frozenset([i]) for i in active)
        elif pattern == "all_equal":
            key = frozenset([frozenset(active)])
        else:
            # pattern is a tuple of frozensets
            # Project onto active rays
            groups = []
            for group in pattern:
                active_in_group = frozenset(i for i in group if i in active)
                if active_in_group:
                    groups.append(active_in_group)
            # Singletons that aren't in any group
            covered = set()
            for g in groups:
                covered.update(g)
            for i in active:
                if i not in covered:
                    groups.append(frozenset([i]))
            key = frozenset(groups)
        
        if key not in seen:
            seen.add(key)
            result.append(pattern)
    
    return result


def search_stable_Fa(a: int, target_c1_E, target_c1_F, target_c2=None,
                     max_delta=10, verbose=True, H_coeffs=None):
    """Search for stable rank-2 bundles on F_a with given c1 and optionally c2.
    
    Gauge: A1 = A2 = 0. Then A3, A4 are determined by c1 constraint.
    
    H_coeffs: (alpha, beta) for H = alpha*E + beta*F. Default: (a+1, 1).
    """
    if H_coeffs is None:
        H_coeffs = (a + 1, 1)  # Default ample: α = a+1, β = 1 gives α' = 1 > 0
    
    alpha, beta = H_coeffs
    fan = fan_Fa(a)
    
    # Compute h_i = H · D_i
    # H = alpha*E + beta*F
    # D1 = E: H·D1 = alpha*E² + beta*EF = beta (since E²=0, EF=1... wait)
    # Actually: H·D_i = (alpha*E + beta*F) · D_i
    # On F_a: E²=0, EF=1, F²=-a
    # D1 = E: H·E = alpha*0 + beta*1 = beta
    # D2 = F: H·F = alpha*1 + beta*(-a) = alpha - a*beta
    # D3 = E: H·E = beta
    # D4 = aE+F: H·(aE+F) = a*(H·E) + H·F = a*beta + alpha - a*beta = alpha
    h_weights = [
        beta,           # H·D1 = H·E = beta
        alpha - a*beta, # H·D2 = H·F = alpha - a*beta  
        beta,           # H·D3 = H·E = beta
        alpha,          # H·D4 = H·(aE+F) = alpha
    ]
    
    if verbose:
        print(f"  H = {alpha}E + {beta}F")
        print(f"  H·D_i = {h_weights}")
        assert all(h > 0 for h in h_weights), f"H not ample! h_weights={h_weights}"
    
    patterns = generate_patterns_4rays()
    results = []
    checked = 0
    t0 = time.time()
    
    if verbose:
        print(f"Searching rank-2 stable bundles on F_{a}")
        print(f"  c1 = {target_c1_E}·E + {target_c1_F}·F")
        if target_c2 is not None:
            print(f"  c2 = {target_c2}")
        print(f"  Δ range: [1, {max_delta}]")
        print()
    
    for d1 in range(0, max_delta + 1):
        found_this = 0
        for d2 in range(0, max_delta + 1):
            for d3 in range(0, max_delta + 1):
                for d4 in range(0, max_delta + 1):
                    # Skip all-zero (not a bundle)
                    if d1 + d2 + d3 + d4 == 0:
                        continue
                    # Compute A4
                    num_A4 = -(target_c1_F + d2 + d4)
                    if num_A4 % 2 != 0:
                        continue
                    A4 = num_A4 // 2
                    
                    # Compute A3
                    num_A3 = -target_c1_E - d1 - d3 + a * (target_c1_F + d2)
                    if num_A3 % 2 != 0:
                        continue
                    A3 = num_A3 // 2
                    
                    deltas_tuple = (d1, d2, d3, d4)
                    A_tuple = (0, 0, A3, A4)
                    
                    # Only iterate over patterns that matter for active rays
                    active = [i for i in range(4) if deltas_tuple[i] > 0]
                    effective_patterns = get_effective_patterns(active, patterns)
                    
                    for pattern in effective_patterns:
                        checked += 1
                        
                        if not is_stable_kool(deltas_tuple, pattern, h_weights):
                            continue
                        
                        # Compute Chern classes
                        c1_E, c1_F, c2 = compute_c1_c2_kool_Fa(
                            a, A_tuple, deltas_tuple, pattern)
                        
                        if int(c1_E) != target_c1_E or int(c1_F) != target_c1_F:
                            continue  # safety
                        
                        c2_int = int(c2)
                        if target_c2 is not None and c2_int != target_c2:
                            continue
                        
                        results.append({
                            'A': A_tuple,
                            'deltas': deltas_tuple,
                            'pattern': str(pattern),
                            'c1_E': int(c1_E),
                            'c1_F': int(c1_F),
                            'c2': c2_int,
                        })
                        found_this += 1
        
        if verbose:
            elapsed = time.time() - t0
            print(f"  d1={d1:2d}/{max_delta} | {elapsed:5.1f}s | checked={checked:,} | "
                  f"found={len(results):4d} | +{found_this} this round")
    
    elapsed = time.time() - t0
    if verbose:
        print(f"\n  Total: {len(results)} bundles in {elapsed:.1f}s")
        c2_counts = {}
        for r in results:
            c2_counts[r['c2']] = c2_counts.get(r['c2'], 0) + 1
        if c2_counts:
            print(f"\n  By c2:")
            for c2v in sorted(c2_counts.keys()):
                print(f"    c2={c2v}: {c2_counts[c2v]} bundles")
    
    return results


if __name__ == "__main__":
    # F_0 = P1xP1, c1 = D3 = E (f3=1, f4=0), H = D1+D2 = E+F
    # H·D1 = (E+F)·E = 1, H·D2 = (E+F)·F = 1, H·D3 = 1, H·D4 = (E+F)·F = 1
    # c1·H = E·(E+F) = 1 (odd ✓), c1² = E² = 0
    
    a = 0  # F_0 = P1xP1
    target_c1_E = 1  # c1 = E = D3
    target_c1_F = 0
    H_coeffs = (1, 1)  # H = E + F = D1 + D2 (ample: β=1>0, α'=1-0=1>0)
    
    print("="*60)
    print(f"  F_0 = P1×P1, rank 2, c1 = E (f3=1, f4=0)")
    print(f"  H = E + F = D1 + D2")
    print(f"  c1·H = 1 (odd), c1² = 0")
    print("="*60)
    
    results = search_stable_Fa(a=0, target_c1_E=1, target_c1_F=0,
                               target_c2=None, max_delta=6, verbose=True,
                               H_coeffs=H_coeffs)
    
    if results:
        print(f"\nFirst 20 bundles:")
        for idx, r in enumerate(results[:20], 1):
            print(f"  #{idx}: A={r['A']}, Δ={r['deltas']}, pat={r['pattern']}, c2={r['c2']}")
        if len(results) > 20:
            print(f"  ... ({len(results)-20} more)")
