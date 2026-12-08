"""
Core helper functions for computing Betti numbers of moduli of toric sheaves.

Provides:
- Weight computation from torus actions
- E(x_σ) computation from bifiltration data
- Ext¹ formula (Ginzburg / BB decomposition)
- Weight classification (positive/negative for BB)
- Singularity introduction for torsion-free sheaves
- Pretty printing utilities
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from toric_stability import (
    Fan, KlyachkoFiltration, KlyachkoBundle,
    fan_P2, compute_bifiltration, subspace_dim, intersect_subspaces,
)


# ─── Weights from torus action ───────────────────────────────────────────────

def compute_weights_from_action(fan: Fan, action_matrix: np.ndarray) -> dict[int, np.ndarray]:
    """Compute ω_ρ for each ray from the torus action matrix.

    action_matrix: shape (torus_rank, num_rays).
    Column i = exponent vector of the action on the i-th hom coord.
    """
    weights = {}
    for ray_idx in range(len(fan.rays)):
        weights[ray_idx] = action_matrix[:, ray_idx].astype(int)
    return weights


def find_opposite_ray(fan: Fan, cone_index: int) -> int:
    """For a smooth complete 2d fan, find the ray NOT in the given cone."""
    ray1_idx, ray2_idx = fan.cones[cone_index]
    all_rays = set(range(len(fan.rays)))
    return (all_rays - {ray1_idx, ray2_idx}).pop()


# ─── Bifiltration with singularities ─────────────────────────────────────────

def compute_E_intersection(bundle: KlyachkoBundle, cone_index: int, padding: int = 2) -> dict[tuple[int, int], int]:
    """Compute E^{ρ₁ρ₂}(i,j) = dim(E^ρ₁(i) ∩ E^ρ₂(j)) for a cone.

    padding: how many extra cells beyond the filtration support to compute.
    For singularity depth d, use padding = d + 1.

    Returns dict: (i, j) -> dimension of intersection.
    """
    n = bundle.rank
    ray1_idx, ray2_idx = bundle.fan.cones[cone_index]
    filt1 = bundle.filtrations[ray1_idx]
    filt2 = bundle.filtrations[ray2_idx]

    # Memoizado: el resultado depende solo del contenido de las dos
    # filtraciones y del padding.  La clave usa los bytes exactos de cada
    # nivel, asi que dos filtraciones distintas nunca comparten entrada.
    key = (n, padding, _filtration_key(filt1), _filtration_key(filt2))
    hit = _E_INT_CACHE.get(key)
    if hit is not None:
        return dict(hit)
    result = _compute_E_intersection_uncached(filt1, filt2, n, padding)
    if len(_E_INT_CACHE) > _E_INT_CACHE_MAX:
        _E_INT_CACHE.clear()
    _E_INT_CACHE[key] = result
    return dict(result)


_E_INT_CACHE = {}
_E_INT_CACHE_MAX = 200000


def _filtration_key(filt):
    return tuple(sorted((int(lvl), np.asarray(M).shape, np.asarray(M, dtype=float).tobytes())
                        for lvl, M in filt.levels.items()))


def _compute_E_intersection_uncached(filt1, filt2, n, padding):
    support1 = filt1.support()
    support2 = filt2.support()
    i_values = list(range(support1.start - padding, support1.stop + 2)) if len(support1) else [0, 1]
    j_values = list(range(support2.start - padding, support2.stop + 2)) if len(support2) else [0, 1]

    result = {}
    for i in i_values:
        for j in j_values:
            E1 = filt1.filtration_at(i)
            E2 = filt2.filtration_at(j)
            d = subspace_dim(intersect_subspaces(E1, E2, n), n)
            result[(i, j)] = d
    return result


def m_from_E_intersection(E_int: dict[tuple[int, int], int]) -> dict[tuple[int, int], int]:
    """Compute m(i,j) = E(i,j) + E(i+1,j+1) - E(i+1,j) - E(i,j+1) from intersection dims.

    Returns only nonzero entries.
    """
    result = {}
    all_i = sorted(set(k[0] for k in E_int.keys()))
    all_j = sorted(set(k[1] for k in E_int.keys()))

    for i in all_i:
        for j in all_j:
            e_ij = E_int.get((i, j), 0)
            e_i1j = E_int.get((i + 1, j), 0)
            e_ij1 = E_int.get((i, j + 1), 0)
            e_i1j1 = E_int.get((i + 1, j + 1), 0)
            m = e_ij - e_i1j - e_ij1 + e_i1j1
            if m != 0:
                result[(i, j)] = m
    return result


def introduce_singularity(E_int: dict[tuple[int, int], int],
                          sing_point: tuple[int, int]) -> dict[tuple[int, int], int]:
    """Introduce a singularity at (i₀, j₀): reduce E^{ρ₁ρ₂}(i₀, j₀) by 1.

    Returns a new E_intersection dict with the modification applied.
    """
    E_new = dict(E_int)
    i0, j0 = sing_point
    E_new[(i0, j0)] = E_new.get((i0, j0), 0) - 1
    return E_new


def find_valid_singularities(E_int: dict[tuple[int, int], int]) -> list[tuple[int, int]]:
    """Find valid singularity positions in an E-intersection table.

    A position (i₀, j₀) is valid for a d=1 singularity iff:
      - E(i₀, j₀) = 1 (there's a 1-dim block to remove)
      - It's on the "extreme" of the nonzero region, meaning it's a corner
        of the 1-valued region adjacent to the 0-boundary.

    Concretely: (i₀, j₀) with E(i₀,j₀)=1, and either:
      - E(i₀+1, j₀) = 0 and E(i₀, j₀+1) = 0  (bottom-right corner)
      - E(i₀-1, j₀) = rank and E(i₀, j₀-1) = rank won't work...

    Actually the two corners are:
      - The 1 with E(i₀+1, j₀)=0 (or equivalently at the max-i boundary of the 1-region)
      - The 1 with E(i₀, j₀+1)=0 (at the max-j boundary of the 1-region)

    For our rank-2 staircase shapes, these are the two exposed corners where
    a 1 touches the zero region on both the i+1 and j+1 sides respectively.
    """
    valid = []
    for (i, j), val in E_int.items():
        if val != 1:
            continue
        # Check: is this at an extreme of the nonzero region?
        # A valid corner: E(i+1,j)=0 OR E(i,j+1)=0
        # (the entry is on the boundary of the 1-valued staircase)
        below = E_int.get((i + 1, j), 0)
        right = E_int.get((i, j + 1), 0)
        if below == 0 and right == 0:
            valid.append((i, j))
    return valid


# ─── E(x_σ) contribution ─────────────────────────────────────────────────────

def compute_E_contribution_from_m(m_dict: dict[tuple[int, int], int],
                                  fan: Fan, cone_index: int,
                                  weights: dict[int, np.ndarray]) -> dict[tuple[int, ...], int]:
    """Compute E(x_{ρ₁ρ₂}) = Σ (ω_ρ₁/ω_opp)^i · (ω_ρ₂/ω_opp)^j · m(i,j).

    Works from an m_dict (possibly modified by singularities).
    """
    ray1_idx, ray2_idx = fan.cones[cone_index]
    opp_idx = find_opposite_ray(fan, cone_index)

    w1 = weights[ray1_idx] - weights[opp_idx]
    w2 = weights[ray2_idx] - weights[opp_idx]

    poly = {}
    for (i, j), m in m_dict.items():
        if m == 0:
            continue
        exp = tuple(int(x) for x in i * w1 + j * w2)
        poly[exp] = poly.get(exp, 0) + m

    return poly


def compute_E_contribution(bundle: KlyachkoBundle, cone_index: int,
                           weights: dict[int, np.ndarray]) -> dict[tuple[int, ...], int]:
    """Compute E(x_{ρ₁ρ₂}) directly from the bundle (no singularities)."""
    fan = bundle.fan
    ray1_idx, ray2_idx = fan.cones[cone_index]
    opp_idx = find_opposite_ray(fan, cone_index)

    w1 = weights[ray1_idx] - weights[opp_idx]
    w2 = weights[ray2_idx] - weights[opp_idx]

    mults = compute_bifiltration(bundle, cone_index)

    poly = {}
    for (i, j), m in mults.items():
        if m == 0:
            continue
        exp = tuple(int(x) for x in i * w1 + j * w2)
        poly[exp] = poly.get(exp, 0) + m

    return poly


# ─── Polynomial utilities ─────────────────────────────────────────────────────

def poly_bar(poly: dict[tuple[int, ...], int]) -> dict[tuple[int, ...], int]:
    """Bar involution: χ ↦ χ⁻¹ (negate all exponents)."""
    return {tuple(-e for e in exp): coeff for exp, coeff in poly.items()}


def format_laurent_poly(poly: dict[tuple[int, ...], int], var_names: list[str] = None) -> str:
    """Pretty-print a Laurent polynomial."""
    if not poly:
        return "0"

    if var_names is None:
        dim = len(next(iter(poly.keys())))
        var_names = [f"t{i+1}" for i in range(dim)]

    terms = []
    for exp, coeff in sorted(poly.items()):
        if coeff == 0:
            continue
        factors = []
        for k, e in enumerate(exp):
            if e == 0:
                continue
            elif e == 1:
                factors.append(var_names[k])
            elif e == -1:
                factors.append(f"{var_names[k]}⁻¹")
            else:
                factors.append(f"{var_names[k]}^{e}")

        monomial = "·".join(factors) if factors else "1"

        if coeff == 1:
            terms.append(monomial)
        elif coeff == -1:
            terms.append(f"-{monomial}")
        else:
            terms.append(f"{coeff}·{monomial}")

    return " + ".join(terms).replace(" + -", " - ")


# ─── Ext¹ formula ────────────────────────────────────────────────────────────

def _poly_mul(p1, p2):
    """Multiply two Laurent polynomials (dict-based)."""
    result = {}
    for e1, c1 in p1.items():
        if c1 == 0:
            continue
        for e2, c2 in p2.items():
            if c2 == 0:
                continue
            e = (e1[0] + e2[0], e1[1] + e2[1])
            result[e] = result.get(e, 0) + c1 * c2
    return {k: v for k, v in result.items() if v != 0}


def _poly_add(p1, p2, sign=1):
    """Add two Laurent polynomials. sign=-1 for subtraction."""
    result = dict(p1)
    for e, c in p2.items():
        result[e] = result.get(e, 0) + sign * c
    return {k: v for k, v in result.items() if v != 0}


def _mono_to_poly(mono):
    """Convert (1 - monomial) to a polynomial dict."""
    return {(0, 0): 1, mono: -1}


def _poly_divmod(numer, denom):
    """Polynomial long division in the Laurent ring.
    
    Divides numer by denom. Assumes exact division (no remainder).
    denom should be of the form (1 - monomial) or a product thereof.
    
    Strategy: find the leading term of numer / leading term of denom,
    subtract, repeat. Uses min exponent as "leading".
    """
    # For (1 - a) type divisors, use the recurrence approach:
    # But for general denom, do iterative subtraction.
    
    # Better: factor denom as product of (1 - a_i) and divide one at a time.
    # This is handled by the caller.
    raise NotImplementedError("Use _poly_div_by_1_minus_mono iteratively")


def _poly_div_by_1_minus_mono(numer, mono):
    """Exact division of a Laurent polynomial by (1 - mono).
    
    Given P and monomial exponent a, compute Q = P / (1 - t^a).
    Uses: P = Q·(1 - t^a) means Q[e] - Q[e-a] = P[e]
    i.e., Q[e] = P[e] + Q[e-a]
    
    Process exponents in increasing order along the 'a' direction:
    projection of e onto a determines the processing order.
    """
    mx, my = mono
    
    # All exponents that could appear in Q: start from numer's support
    # and propagate along +mono direction.
    # Q[e] = P[e] + Q[e-a], so Q can have terms beyond P's support.
    
    # Process order: sort by dot product with mono (increasing).
    # This ensures when we compute Q[e], Q[e-a] is already known.
    # The "first" terms (lowest projection) have Q[e-a] = 0.
    
    # But we don't know all exponents of Q in advance.
    # Solution: process iteratively — start with P's support,
    # and whenever Q[e] != 0, add e+a to the processing queue.
    
    import heapq
    
    # Priority: projection onto mono direction
    def proj(e):
        return e[0] * mx + e[1] * my
    
    Q = {}
    # Initialize with all source terms from P
    heap = []  # (projection, exponent)
    in_heap = set()
    
    for e in numer:
        p = proj(e)
        heapq.heappush(heap, (p, e))
        in_heap.add(e)
    
    while heap:
        _, e = heapq.heappop(heap)
        pred = (e[0] - mx, e[1] - my)
        q_val = numer.get(e, 0) + Q.get(pred, 0)
        if q_val != 0:
            Q[e] = q_val
            # Propagate: Q[e] contributes to Q[e+a] via Q[e+a] = P[e+a] + Q[e]
            succ = (e[0] + mx, e[1] + my)
            if succ not in in_heap:
                in_heap.add(succ)
                heapq.heappush(heap, (proj(succ), succ))
    
    return Q


def compute_ext1_fast(bundle, weights, m_dicts=None):
    """Compute Ext¹(E,E) using pure dict polynomial arithmetic (no sympy).
    
    Strategy:
    1. Compute common denominator D = product of all (1-ω_i) factors (6 for P²)
    2. For each cone, multiply numerator E·Ē by the complementary factors
    3. Sum all numerators over common denom
    4. Divide by each (1-ω_i) factor iteratively
    
    Returns dict {(e1,e2): coeff} or empty dict if zero.
    """
    fan = bundle.fan
    
    # Collect all denominator factors and cone numerators
    cone_data = []  # (E_E_bar, [mono1, mono2]) for each cone
    all_monos = []  # all (1-mono) factors across all cones
    
    for cone_idx in range(len(fan.cones)):
        ray1_idx, ray2_idx = fan.cones[cone_idx]
        opp_idx = find_opposite_ray(fan, cone_idx)
        
        if m_dicts is not None:
            E_dict = compute_E_contribution_from_m(m_dicts[cone_idx], fan, cone_idx, weights)
        else:
            E_dict = compute_E_contribution(bundle, cone_idx, weights)
        
        E_bar = poly_bar(E_dict)
        numer = _poly_mul(E_dict, E_bar)
        
        mono1 = tuple(int(x) for x in weights[opp_idx] - weights[ray1_idx])
        mono2 = tuple(int(x) for x in weights[opp_idx] - weights[ray2_idx])
        
        cone_data.append((numer, [mono1, mono2]))
        all_monos.append(mono1)
        all_monos.append(mono2)
    
    # Get unique denominator factors
    unique_monos = list(dict.fromkeys(all_monos))  # preserve order, deduplicate
    
    # Common denominator = product of all (1 - t^a_i)
    # For each cone, its "complementary factors" are the ones NOT in its own denom.
    # Cone i has factors [mono_i1, mono_i2]. Complementary = unique_monos - {mono_i1, mono_i2}
    
    # Build total numerator: Σ_cones [ E·Ē · Π_{complementary (1-t^a)} ]
    # Then total_numer = D_poly - total_numer_sum, where D_poly = Π all (1-t^a)
    
    # First compute D_poly (full denominator as polynomial)
    D_poly = {(0, 0): 1}
    for mono in unique_monos:
        D_poly = _poly_mul(D_poly, _mono_to_poly(mono))
    
    # For each cone, compute complementary product and multiply with E·Ē
    total_numer_sum = {}
    for cone_idx, (numer, cone_monos) in enumerate(cone_data):
        # Complementary factors for this cone
        comp_poly = {(0, 0): 1}
        remaining = list(unique_monos)
        for m in cone_monos:
            if m in remaining:
                remaining.remove(m)
        for m in remaining:
            comp_poly = _poly_mul(comp_poly, _mono_to_poly(m))
        
        # Cone contribution to numerator: E·Ē · complementary
        cone_numer = _poly_mul(numer, comp_poly)
        total_numer_sum = _poly_add(total_numer_sum, cone_numer)
    
    # Ext¹ numerator = D_poly - total_numer_sum (since Ext¹ = 1 - Σ fractions)
    ext1_numer = _poly_add(D_poly, total_numer_sum, sign=-1)
    
    # Now divide ext1_numer by each (1-mono) factor
    result = ext1_numer
    for mono in unique_monos:
        result = _poly_div_by_1_minus_mono(result, mono)
    
    return result


def classify_weights_fast(ext1_poly):
    """Classify monomials in Ext¹ polynomial by weight sign.
    
    Same convention as classify_weights:
      - t₂ exp < 0 → negative
      - t₂ exp > 0 → positive
      - t₂ exp = 0, t₁ exp < 0 → negative
      - t₂ exp = 0, t₁ exp > 0 → positive
      - all exps = 0 → zero
    """
    n_positive = 0
    n_negative = 0
    n_zero = 0
    
    if not ext1_poly:
        return {'positive': 0, 'negative': 0, 'zero': 0, 'n_i': 0, 'dim_fixed_tangent': 0}
    
    for (e1, e2), coeff in ext1_poly.items():
        if e2 < 0:
            sign = -1
        elif e2 > 0:
            sign = 1
        elif e1 < 0:
            sign = -1
        elif e1 > 0:
            sign = 1
        else:
            sign = 0
        
        if sign > 0:
            n_positive += coeff
        elif sign < 0:
            n_negative += coeff
        else:
            n_zero += coeff
    
    return {
        'positive': n_positive,
        'negative': n_negative,
        'zero': n_zero,
        'n_i': n_positive,
        'dim_fixed_tangent': n_zero,
    }


def compute_ext1(bundle: KlyachkoBundle, weights: dict[int, np.ndarray],
                 m_dicts: dict[int, dict] = None):
    """Compute Ext¹(E,E) via formula (40).

    If m_dicts is provided, uses those instead of computing from bundle.
    m_dicts: {cone_index: m_dict} for each cone.

    Returns (sympy_expr, tuple_of_variables).
    NOTE: For performance, prefer compute_ext1_fast + classify_weights_fast.
    """
    import sympy
    from sympy import symbols, cancel, simplify

    fan = bundle.fan
    dim = len(next(iter(weights.values())))

    t = symbols(' '.join(f't{i+1}' for i in range(dim)))
    if dim == 1:
        t = (t,)

    def weight_to_monomial(w):
        result = sympy.Integer(1)
        for k, e in enumerate(w):
            if e != 0:
                result *= t[k] ** int(e)
        return result

    def poly_dict_to_sympy(poly_dict):
        result = sympy.Integer(0)
        for exp, coeff in poly_dict.items():
            monomial = sympy.Integer(coeff)
            for k, e in enumerate(exp):
                if e != 0:
                    monomial *= t[k] ** int(e)
            result += monomial
        return result

    ext1_expr = sympy.Integer(1)

    for cone_idx in range(len(fan.cones)):
        ray1_idx, ray2_idx = fan.cones[cone_idx]
        opp_idx = find_opposite_ray(fan, cone_idx)

        if m_dicts is not None:
            E_dict = compute_E_contribution_from_m(m_dicts[cone_idx], fan, cone_idx, weights)
        else:
            E_dict = compute_E_contribution(bundle, cone_idx, weights)

        E_expr = poly_dict_to_sympy(E_dict)
        E_bar_expr = poly_dict_to_sympy(poly_bar(E_dict))

        factor1 = 1 - weight_to_monomial(weights[opp_idx] - weights[ray1_idx])
        factor2 = 1 - weight_to_monomial(weights[opp_idx] - weights[ray2_idx])
        denom = factor1 * factor2

        ext1_expr -= E_expr * E_bar_expr / denom

    ext1_expr = cancel(ext1_expr)
    ext1_expr = simplify(ext1_expr)

    return ext1_expr, t


# ─── Weight classification for BB decomposition ──────────────────────────────

def classify_weights(ext1_expr, t_vars):
    """Classify monomials in Ext¹ by weight sign for a generic λ.

    Convention (lexicographic on t₂ first, then t₁):
      - t₂ exp < 0 → negative
      - t₂ exp > 0 → positive
      - t₂ exp = 0, t₁ exp < 0 → negative
      - t₂ exp = 0, t₁ exp > 0 → positive
      - all exps = 0 → zero (tangent to fixed locus)
    """
    import sympy

    expr = sympy.expand(ext1_expr)
    terms = expr.as_coefficients_dict()

    n_positive = 0
    n_negative = 0
    n_zero = 0

    for monomial, coeff in terms.items():
        powers = monomial.as_powers_dict()
        exps = [int(powers.get(tv, 0)) for tv in t_vars]

        exp_t2 = exps[1] if len(exps) > 1 else 0
        exp_t1 = exps[0]

        if exp_t2 < 0:
            sign = -1
        elif exp_t2 > 0:
            sign = 1
        elif exp_t1 < 0:
            sign = -1
        elif exp_t1 > 0:
            sign = 1
        else:
            sign = 0

        c = int(coeff)
        if sign > 0:
            n_positive += c
        elif sign < 0:
            n_negative += c
        else:
            n_zero += c

    return {
        'positive': n_positive,
        'negative': n_negative,
        'zero': n_zero,
        'n_i': n_positive,
        'dim_fixed_tangent': n_zero,
    }


# ─── Pretty printing ─────────────────────────────────────────────────────────

def print_bifiltration_matrix(m_dict: dict[tuple[int, int], int],
                              r1_name: str, r2_name: str):
    """Pretty-print an m(i,j) matrix."""
    if not m_dict:
        print(f"  Cone ({r1_name},{r2_name}): all zero")
        return

    i_vals = sorted(set(k[0] for k in m_dict.keys()))
    j_vals = sorted(set(k[1] for k in m_dict.keys()))

    print(f"  Cone ({r1_name},{r2_name}): m(i,j)")
    print("  %6s" % "i\\j", end="")
    for j in j_vals:
        print(f"  {j:>3}", end="")
    print()

    for i in i_vals:
        print(f"  {i:>6}", end="")
        for j in j_vals:
            val = m_dict.get((i, j), 0)
            print(f"  {val:>3}", end="")
        print()
    print()


def print_E_intersection(E_int: dict[tuple[int, int], int],
                         r1_name: str, r2_name: str):
    """Pretty-print E^{ρ₁ρ₂}(i,j) = dim intersection matrix."""
    if not E_int:
        print(f"  E^{{{r1_name}{r2_name}}}(i,j): empty")
        return

    # Only show the interesting range (where values change)
    i_vals = sorted(set(k[0] for k in E_int.keys()))
    j_vals = sorted(set(k[1] for k in E_int.keys()))

    print(f"  E^{{{r1_name}{r2_name}}}(i,j) = dim(E^{r1_name}(i) ∩ E^{r2_name}(j)):")
    print("  %6s" % "i\\j", end="")
    for j in j_vals:
        print(f"  {j:>3}", end="")
    print()

    for i in i_vals:
        print(f"  {i:>6}", end="")
        for j in j_vals:
            val = E_int.get((i, j), 0)
            print(f"  {val:>3}", end="")
        print()
    print()
