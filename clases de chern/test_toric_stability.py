"""
Property-based tests for toric_stability.py using hypothesis.

Tests are tagged with the property they validate and the requirement they trace to.
"""

import numpy as np
from hypothesis import given, settings, HealthCheck
from hypothesis import strategies as st

from fractions import Fraction

from toric_stability import (
    Fan,
    KlyachkoBundle,
    KlyachkoFiltration,
    bundle_direct_sum_P1xP1,
    bundle_tangent_P2,
    compute_bifiltration,
    compute_chern_class,
    intersect_subspaces,
    subspace_basis,
    subspace_dim,
    sum_subspaces,
)


# ---------------------------------------------------------------------------
# Strategies
# ---------------------------------------------------------------------------


@st.composite
def row_basis_matrix(draw, n: int | None = None, max_n: int = 5):
    """Generate a random row-basis matrix representing a subspace of R^n.

    Uses integer entries to avoid numerical precision issues that would
    create spurious failures unrelated to the mathematical property.

    Parameters
    ----------
    n : int or None
        Ambient dimension. If None, drawn randomly from [2, max_n].
    max_n : int
        Maximum ambient dimension when n is not specified.

    Returns
    -------
    tuple[np.ndarray, int]
        (basis_matrix, n) where basis_matrix has shape (d, n) with d <= n.
    """
    if n is None:
        n = draw(st.integers(min_value=2, max_value=max_n))

    # Choose subspace dimension between 0 and n
    d = draw(st.integers(min_value=0, max_value=n))

    if d == 0:
        return np.empty((0, n), dtype=float), n

    # Generate a random d x n matrix with small integer entries.
    # Integer entries ensure clean numerical behavior with SVD-based
    # rank detection (threshold 1e-10), avoiding spurious near-zero
    # singular values from floating-point noise.
    entries = draw(
        st.lists(
            st.lists(
                st.integers(min_value=-5, max_value=5),
                min_size=n,
                max_size=n,
            ),
            min_size=d,
            max_size=d,
        )
    )
    mat = np.array(entries, dtype=float)

    # Reduce to a proper basis (may reduce rank)
    basis = subspace_basis(mat, n)
    return basis, n


@st.composite
def subspace_pair(draw, max_n: int = 5):
    """Generate a pair of subspaces of the same R^n.

    Returns
    -------
    tuple[np.ndarray, np.ndarray, int]
        (A, B, n) where A and B are row-basis matrices for subspaces of R^n.
    """
    n = draw(st.integers(min_value=2, max_value=max_n))

    # Generate first subspace
    A, _ = draw(row_basis_matrix(n=n))

    # Generate second subspace
    B, _ = draw(row_basis_matrix(n=n))

    return A, B, n


# ---------------------------------------------------------------------------
# Property 3: Subspace dimension formula (Grassmann's formula)
# ---------------------------------------------------------------------------


# Feature: toric-stability, Property 3: Subspace dimension formula
@given(data=subspace_pair(max_n=5))
@settings(max_examples=100)
def test_subspace_dimension_formula(data):
    """Property 3: Subspace dimension formula.

    For any two subspaces A, B of R^n:
        dim(A ∩ B) + dim(A + B) == dim(A) + dim(B)

    This is the Grassmann dimension formula, a fundamental identity in
    linear algebra.

    **Validates: Requirements 2.5**
    """
    A, B, n = data

    dim_A = subspace_dim(A, n)
    dim_B = subspace_dim(B, n)

    intersection = intersect_subspaces(A, B, n)
    dim_intersection = subspace_dim(intersection, n)

    sum_space = sum_subspaces(A, B, n)
    dim_sum = subspace_dim(sum_space, n)

    # Grassmann's formula
    assert dim_intersection + dim_sum == dim_A + dim_B, (
        f"Grassmann formula violated: "
        f"dim(A∩B)={dim_intersection} + dim(A+B)={dim_sum} = {dim_intersection + dim_sum} "
        f"!= dim(A)={dim_A} + dim(B)={dim_B} = {dim_A + dim_B} "
        f"(n={n})"
    )


# ---------------------------------------------------------------------------
# Strategies for Fan generation
# ---------------------------------------------------------------------------


@st.composite
def fan_with_cones(draw, min_rays: int = 2, max_rays: int = 6):
    """Generate a random fan with integer ray vectors and valid cone structure.

    Generates rays with integer coordinates in [-5, 5] and cones as pairs
    of ray indices. Uses dummy values for pic_basis, ray_classes, and intersect
    since they are not needed for the smoothness check.

    Parameters
    ----------
    min_rays : int
        Minimum number of rays.
    max_rays : int
        Maximum number of rays.

    Returns
    -------
    Fan
        A Fan object with random rays and cone structure.
    """
    num_rays = draw(st.integers(min_value=min_rays, max_value=max_rays))

    # Generate rays as integer vectors in [-5, 5], excluding the zero vector
    rays = draw(
        st.lists(
            st.tuples(
                st.integers(min_value=-5, max_value=5),
                st.integers(min_value=-5, max_value=5),
            ).filter(lambda r: r != (0, 0)),
            min_size=num_rays,
            max_size=num_rays,
        )
    )

    # Generate cones as pairs of distinct ray indices
    all_pairs = [
        (i, j) for i in range(num_rays) for j in range(i + 1, num_rays)
    ]
    if len(all_pairs) == 0:
        cones = []
    else:
        num_cones = draw(st.integers(min_value=1, max_value=max(1, len(all_pairs))))
        cones = draw(
            st.lists(
                st.sampled_from(all_pairs),
                min_size=num_cones,
                max_size=num_cones,
                unique=True,
            )
        )

    # Dummy values for fields not needed by is_smooth()
    pic_basis = ["H"]
    ray_classes = {i: [(Fraction(1), 0)] for i in range(num_rays)}
    intersect = lambda d1, d2: 0

    fan = Fan(
        rays=rays,
        cones=cones,
        pic_basis=pic_basis,
        ray_classes=ray_classes,
        intersect=intersect,
    )
    return fan


# ---------------------------------------------------------------------------
# Property 1: Smoothness check equals determinant condition
# ---------------------------------------------------------------------------


# Feature: toric-stability, Property 1: Smoothness check equals determinant condition
@given(fan=fan_with_cones(min_rays=2, max_rays=6))
@settings(max_examples=100)
def test_smoothness_check_equals_determinant_condition(fan):
    """Property 1: Smoothness check equals determinant condition.

    For any fan specified by rays and cones, `is_smooth()` returns True
    if and only if for every cone (i, j), |det([ray_i, ray_j])| == 1.

    We independently compute the determinant condition and verify it matches
    the output of `fan.is_smooth()`.

    **Validates: Requirements 1.2**
    """
    # Independently compute the expected smoothness result
    expected_smooth = True
    for i, j in fan.cones:
        ray_i = fan.rays[i]
        ray_j = fan.rays[j]
        det = ray_i[0] * ray_j[1] - ray_i[1] * ray_j[0]
        if abs(det) != 1:
            expected_smooth = False
            break

    assert fan.is_smooth() == expected_smooth, (
        f"is_smooth() returned {fan.is_smooth()} but expected {expected_smooth}. "
        f"Rays: {fan.rays}, Cones: {fan.cones}"
    )


# ---------------------------------------------------------------------------
# Strategies for KlyachkoFiltration generation
# ---------------------------------------------------------------------------


@st.composite
def klyachko_filtration_strategy(draw, min_rank: int = 2, max_rank: int = 4):
    """Generate a valid KlyachkoFiltration with a decreasing chain of subspaces.

    Strategy:
    1. Pick rank r in [min_rank, max_rank].
    2. Pick number of jump indices (1 to 4).
    3. Generate sorted jump indices.
    4. Build a decreasing chain: start with a random subspace of dimension
       between 1 and r, then at each subsequent jump, select a subspace
       contained in the previous one (by dropping rows).

    Returns
    -------
    KlyachkoFiltration
        A valid filtration with decreasing subspace dimensions.
    """
    rank = draw(st.integers(min_value=min_rank, max_value=max_rank))

    # Number of jump indices
    num_jumps = draw(st.integers(min_value=1, max_value=4))

    # Generate sorted distinct jump indices
    jump_indices = sorted(
        draw(
            st.lists(
                st.integers(min_value=-5, max_value=5),
                min_size=num_jumps,
                max_size=num_jumps,
                unique=True,
            )
        )
    )

    # Build a decreasing chain of subspaces.
    # At the first jump index, we need a subspace of dimension between 0 and rank.
    # At each subsequent jump, the dimension must be <= previous dimension.
    # We start with a random full-rank or near-full-rank matrix and progressively
    # drop rows.

    # Generate an initial random invertible-ish matrix to serve as our basis pool
    # Use integer entries for numerical stability
    entries = draw(
        st.lists(
            st.lists(
                st.integers(min_value=-3, max_value=3),
                min_size=rank,
                max_size=rank,
            ),
            min_size=rank,
            max_size=rank,
        )
    )
    full_matrix = np.array(entries, dtype=float)

    # Get a proper basis for the full matrix (may have rank < r if rows are dependent)
    basis_pool = subspace_basis(full_matrix, rank)
    available_dim = basis_pool.shape[0]

    # If the basis pool is empty (all-zero matrix), just use identity
    if available_dim == 0:
        basis_pool = np.eye(rank)
        available_dim = rank

    # Generate a decreasing sequence of dimensions for the jump indices
    # First dimension: between 1 and available_dim
    dims = []
    current_max = available_dim
    for _ in range(num_jumps):
        if current_max <= 0:
            dims.append(0)
        else:
            d = draw(st.integers(min_value=0, max_value=current_max))
            dims.append(d)
            current_max = d

    # Build levels dict: at each jump index, take the first `dim` rows of basis_pool
    levels = {}
    for idx, dim in zip(jump_indices, dims):
        if dim == 0:
            levels[idx] = np.empty((0, rank), dtype=float)
        else:
            levels[idx] = basis_pool[:dim].copy()

    return KlyachkoFiltration(rank=rank, levels=levels)


# ---------------------------------------------------------------------------
# Property 2: Filtration monotonicity and boundary convention
# ---------------------------------------------------------------------------


# Feature: toric-stability, Property 2: Filtration monotonicity and boundary convention
@given(filt=klyachko_filtration_strategy(min_rank=2, max_rank=4))
@settings(max_examples=100)
def test_filtration_monotonicity_and_boundary(filt):
    """Property 2: Filtration monotonicity and boundary convention.

    For any valid KlyachkoFiltration with rank r:
    1. For any i <= j: dim(filtration_at(i)) >= dim(filtration_at(j))
    2. For i <= min(keys): filtration_at(i) has dimension r (full space)
    3. For i > max(keys): filtration_at(i) has dimension 0

    **Validates: Requirements 2.2, 2.4**
    """
    rank = filt.rank

    if not filt.levels:
        # Trivial filtration: always full space
        return

    keys = sorted(filt.levels.keys())
    min_key = keys[0]
    max_key = keys[-1]

    # Check boundary convention: filtration_at(min_key - 1) has full rank
    basis_below = filt.filtration_at(min_key - 1)
    dim_below = subspace_dim(basis_below, rank)
    assert dim_below == rank, (
        f"Boundary violation: filtration_at({min_key - 1}) has dim {dim_below}, "
        f"expected {rank} (full space). keys={keys}"
    )

    # Check boundary convention: filtration_at(max_key + 1) has dimension 0
    basis_above = filt.filtration_at(max_key + 1)
    dim_above = subspace_dim(basis_above, rank)
    assert dim_above == 0, (
        f"Boundary violation: filtration_at({max_key + 1}) has dim {dim_above}, "
        f"expected 0 (zero subspace). keys={keys}"
    )

    # Check monotonicity: for all pairs i <= j in the range covering
    # [min_key - 1, max_key + 1], dim(filtration_at(i)) >= dim(filtration_at(j))
    test_indices = [min_key - 1] + keys + [max_key + 1]
    dims = []
    for i in test_indices:
        basis_i = filt.filtration_at(i)
        dims.append(subspace_dim(basis_i, rank))

    for idx in range(len(test_indices) - 1):
        i = test_indices[idx]
        j = test_indices[idx + 1]
        assert dims[idx] >= dims[idx + 1], (
            f"Monotonicity violation: dim(filtration_at({i}))={dims[idx]} < "
            f"dim(filtration_at({j}))={dims[idx + 1]}. keys={keys}"
        )


# ---------------------------------------------------------------------------
# Unit tests for ChowElement (Task 5.1)
# ---------------------------------------------------------------------------

from toric_stability import ChowElement, fan_P2, fan_P1xP1


class TestChowElement:
    """Unit tests for ChowElement class."""

    def test_init_default(self):
        """ChowElement initializes as multiplicative identity (1, 0, 0)."""
        fan = fan_P2()
        elem = ChowElement(fan)
        assert elem.deg0 == Fraction(1)
        assert elem.deg1 == [Fraction(0)]
        assert elem.deg2 == Fraction(0)

    def test_init_P1xP1(self):
        """ChowElement on P1xP1 has two-dimensional deg1."""
        fan = fan_P1xP1()
        elem = ChowElement(fan)
        assert elem.deg0 == Fraction(1)
        assert elem.deg1 == [Fraction(0), Fraction(0)]
        assert elem.deg2 == Fraction(0)

    def test_from_divisor(self):
        """from_divisor creates 1+D with given coefficients."""
        fan = fan_P2()
        elem = ChowElement.from_divisor(fan, [Fraction(3)])
        assert elem.deg0 == Fraction(1)
        assert elem.deg1 == [Fraction(3)]
        assert elem.deg2 == Fraction(0)

    def test_from_divisor_P1xP1(self):
        """from_divisor on P1xP1 with two basis elements."""
        fan = fan_P1xP1()
        elem = ChowElement.from_divisor(fan, [Fraction(2), Fraction(5)])
        assert elem.deg0 == Fraction(1)
        assert elem.deg1 == [Fraction(2), Fraction(5)]
        assert elem.deg2 == Fraction(0)

    def test_multiply_identity(self):
        """Multiplying by identity returns the same element."""
        fan = fan_P2()
        identity = ChowElement(fan)
        elem = ChowElement.from_divisor(fan, [Fraction(3)])
        result = identity.multiply(elem)
        assert result.deg0 == Fraction(1)
        assert result.deg1 == [Fraction(3)]
        assert result.deg2 == Fraction(0)

    def test_multiply_P2(self):
        """(1+2H)(1+3H) = 1 + 5H + 6 on P2 (H^2=1)."""
        fan = fan_P2()
        a = ChowElement.from_divisor(fan, [Fraction(2)])
        b = ChowElement.from_divisor(fan, [Fraction(3)])
        c = a.multiply(b)
        assert c.deg0 == Fraction(1)
        assert c.deg1 == [Fraction(5)]
        assert c.deg2 == Fraction(6)

    def test_multiply_P1xP1(self):
        """(1+H1)(1+H2) = 1 + H1 + H2 + 1 on P1xP1 (H1.H2=1)."""
        fan = fan_P1xP1()
        a = ChowElement.from_divisor(fan, [Fraction(1), Fraction(0)])
        b = ChowElement.from_divisor(fan, [Fraction(0), Fraction(1)])
        c = a.multiply(b)
        assert c.deg0 == Fraction(1)
        assert c.deg1 == [Fraction(1), Fraction(1)]
        assert c.deg2 == Fraction(1)

    def test_multiply_same_class_P1xP1(self):
        """(1+H1)(1+H1) = 1 + 2H1 + 0 on P1xP1 (H1^2=0)."""
        fan = fan_P1xP1()
        a = ChowElement.from_divisor(fan, [Fraction(1), Fraction(0)])
        b = ChowElement.from_divisor(fan, [Fraction(1), Fraction(0)])
        c = a.multiply(b)
        assert c.deg0 == Fraction(1)
        assert c.deg1 == [Fraction(2), Fraction(0)]
        assert c.deg2 == Fraction(0)  # H1^2 = 0

    def test_power_positive(self):
        """(1+H)^3 = 1 + 3H + 3 on P2."""
        fan = fan_P2()
        a = ChowElement.from_divisor(fan, [Fraction(1)])
        p = a.power(3)
        assert p.deg0 == Fraction(1)
        assert p.deg1 == [Fraction(3)]
        assert p.deg2 == Fraction(3)  # 3*0 + 3*1*1 = 3

    def test_power_negative(self):
        """(1+H)^(-1) = 1 - H + 1 on P2 (m=-1, m(m-1)/2=1)."""
        fan = fan_P2()
        a = ChowElement.from_divisor(fan, [Fraction(1)])
        p = a.power(-1)
        assert p.deg0 == Fraction(1)
        assert p.deg1 == [Fraction(-1)]
        assert p.deg2 == Fraction(1)

    def test_power_zero(self):
        """(1+H)^0 = 1 + 0 + 0 on P2."""
        fan = fan_P2()
        a = ChowElement.from_divisor(fan, [Fraction(1)])
        p = a.power(0)
        assert p.deg0 == Fraction(1)
        assert p.deg1 == [Fraction(0)]
        assert p.deg2 == Fraction(0)

    def test_power_one(self):
        """(1+H)^1 = 1 + H + 0 on P2."""
        fan = fan_P2()
        a = ChowElement.from_divisor(fan, [Fraction(1)])
        p = a.power(1)
        assert p.deg0 == Fraction(1)
        assert p.deg1 == [Fraction(1)]
        assert p.deg2 == Fraction(0)  # 1*0 + 0*1 = 0

    def test_multiply_deg2_propagation(self):
        """Verify deg2 terms propagate correctly through multiplication."""
        fan = fan_P2()
        a = ChowElement(fan)
        a.deg0 = Fraction(1)
        a.deg1 = [Fraction(0)]
        a.deg2 = Fraction(5)

        b = ChowElement(fan)
        b.deg0 = Fraction(2)
        b.deg1 = [Fraction(0)]
        b.deg2 = Fraction(3)

        c = a.multiply(b)
        # deg2 = 1*3 + 2*5 + intersect([0],[0]) = 3 + 10 + 0 = 13
        assert c.deg0 == Fraction(2)
        assert c.deg1 == [Fraction(0)]
        assert c.deg2 == Fraction(13)

    def test_uses_fraction_arithmetic(self):
        """All computations use exact Fraction arithmetic."""
        fan = fan_P2()
        a = ChowElement.from_divisor(fan, [Fraction(1, 3)])
        b = ChowElement.from_divisor(fan, [Fraction(1, 7)])
        c = a.multiply(b)
        assert c.deg1 == [Fraction(1, 3) + Fraction(1, 7)]
        assert c.deg2 == Fraction(1, 3) * Fraction(1, 7)
        assert isinstance(c.deg0, Fraction)
        assert isinstance(c.deg1[0], Fraction)
        assert isinstance(c.deg2, Fraction)


# ---------------------------------------------------------------------------
# Strategies for KlyachkoBundle generation (P1xP1 direct sums)
# ---------------------------------------------------------------------------


@st.composite
def bundle_direct_sum_P1xP1_strategy(draw):
    """Generate a random O(a1,b1)⊕O(a2,b2) bundle on P¹×P¹.

    Uses integer parameters in [-3, 3] to create valid rank-2 bundles.
    These are guaranteed to be valid Klyachko bundles.

    Returns
    -------
    KlyachkoBundle
        A valid rank-2 direct sum bundle on P¹×P¹.
    """
    a1 = draw(st.integers(min_value=-3, max_value=3))
    b1 = draw(st.integers(min_value=-3, max_value=3))
    a2 = draw(st.integers(min_value=-3, max_value=3))
    b2 = draw(st.integers(min_value=-3, max_value=3))
    return bundle_direct_sum_P1xP1(a1, b1, a2, b2)


# ---------------------------------------------------------------------------
# Property 5: Bifiltration multiplicity sum equals rank
# ---------------------------------------------------------------------------


# Feature: toric-stability, Property 5: Bifiltration multiplicity sum equals rank
@given(bundle=bundle_direct_sum_P1xP1_strategy())
@settings(max_examples=100)
def test_bifiltration_multiplicity_sum_equals_rank(bundle):
    """Property 5: Bifiltration multiplicity sum equals rank.

    For any valid KlyachkoBundle and any maximal cone σ, the sum
    Σ_{i,j} m_σ(i,j) equals the rank of the bundle. This is the
    compatibility condition that must hold for all well-defined toric
    vector bundles.

    **Validates: Requirements 4.1, 4.2**
    """
    for cone_idx in range(bundle.fan.num_cones()):
        bif = compute_bifiltration(bundle, cone_idx)
        multiplicity_sum = sum(bif.values())
        assert multiplicity_sum == bundle.rank, (
            f"Bifiltration multiplicity sum {multiplicity_sum} != rank {bundle.rank} "
            f"for cone index {cone_idx} (cone {bundle.fan.cones[cone_idx]}). "
            f"Bifiltration: {bif}"
        )


def test_bifiltration_multiplicity_sum_tangent_P2():
    """Fixed example: bifiltration multiplicity sum for TP² equals rank 2.

    Verifies the property on the tangent bundle of P², which has rank 2
    and 3 maximal cones.

    **Validates: Requirements 4.1, 4.2**
    """
    bundle = bundle_tangent_P2()
    for cone_idx in range(bundle.fan.num_cones()):
        bif = compute_bifiltration(bundle, cone_idx)
        multiplicity_sum = sum(bif.values())
        assert multiplicity_sum == bundle.rank, (
            f"TP² bifiltration multiplicity sum {multiplicity_sum} != rank {bundle.rank} "
            f"for cone index {cone_idx} (cone {bundle.fan.cones[cone_idx]}). "
            f"Bifiltration: {bif}"
        )


# ---------------------------------------------------------------------------
# Unit tests for compute_chern_class (Task 5.4)
# ---------------------------------------------------------------------------


class TestComputeChernClass:
    """Unit tests for compute_chern_class function."""

    def test_chern_tangent_P2(self):
        """TP² has c₁ = 3H and c₂ = 3.

        The tangent bundle of P² is a rank-2 bundle with well-known
        Chern classes: c₁(TP²) = 3H (first Chern class is 3 times the
        hyperplane class) and c₂(TP²) = 3 (Euler characteristic of P²).

        **Validates: Requirements 3.5**
        """
        bundle = bundle_tangent_P2()
        chern = compute_chern_class(bundle)

        assert chern.deg0 == Fraction(1), f"c₀ should be 1, got {chern.deg0}"
        assert chern.deg1 == [Fraction(3)], f"c₁ should be [3] (=3H), got {chern.deg1}"
        assert chern.deg2 == Fraction(3), f"c₂ should be 3, got {chern.deg2}"

    def test_chern_line_bundle_P2_fixed(self):
        """Line bundle O(2) on P² has c₁ = 2H, c₂ = 0.

        A line bundle has rank 1, so c₂ = 0 always. For O(2) on P²,
        the divisor is 2·D₀ + 0·D₁ + 0·D₂, and since D₀ = D₁ = D₂ = H,
        c₁ = 2H.
        """
        fan = fan_P2()
        rank = 1
        # O(2) on P²: jump at ray 0 → 2, ray 1 → 0, ray 2 → 0
        filtrations = {
            0: KlyachkoFiltration(rank, {2: np.array([[1.0]])}),
            1: KlyachkoFiltration(rank, {0: np.array([[1.0]])}),
            2: KlyachkoFiltration(rank, {0: np.array([[1.0]])}),
        }
        bundle = KlyachkoBundle(fan, rank, filtrations)
        chern = compute_chern_class(bundle)

        assert chern.deg0 == Fraction(1), f"c₀ should be 1, got {chern.deg0}"
        assert chern.deg1 == [Fraction(2)], f"c₁ should be [2] (=2H), got {chern.deg1}"
        assert chern.deg2 == Fraction(0), f"c₂ should be 0 for line bundle, got {chern.deg2}"

    def test_chern_O1m3_O03_P1xP1(self):
        """O(1,-3)⊕O(0,3) on P¹×P¹ has c₁ = (1, 0) and c₂ = 3.

        For the direct sum O(1,-3)⊕O(0,3):
        - c₁ = c₁(O(1,-3)) + c₁(O(0,3)) = (H₁ - 3H₂) + 3H₂ = H₁
          So c₁ = (1, 0) in the (H₁, H₂) basis.
        - c₂ = c₁(O(1,-3)) · c₁(O(0,3)) = (H₁ - 3H₂) · (3H₂)
              = 3·H₁·H₂ - 9·H₂² = 3·1 - 9·0 = 3.

        **Validates: Requirements 3.4**
        """
        bundle = bundle_direct_sum_P1xP1(1, -3, 0, 3)
        chern = compute_chern_class(bundle)

        assert chern.deg0 == Fraction(1), f"c₀ should be 1, got {chern.deg0}"
        assert chern.deg1 == [Fraction(1), Fraction(0)], (
            f"c₁ should be [1, 0] (=H₁), got {chern.deg1}"
        )
        assert chern.deg2 == Fraction(3), f"c₂ should be 3, got {chern.deg2}"


# ---------------------------------------------------------------------------
# Property 4: Line bundle Chern class
# ---------------------------------------------------------------------------


@st.composite
def line_bundle_P1xP1_strategy(draw):
    """Generate a random line bundle O(a,b) on P¹×P¹.

    A line bundle on P¹×P¹ has rank 1 and is determined by two integers
    (a, b) representing the bidegree. The Klyachko filtration has a single
    jump at each ray:
      - Ray 0: jump at a (coefficient of D₀)
      - Ray 1: jump at 0 (coefficient of D₁)
      - Ray 2: jump at b (coefficient of D₂)
      - Ray 3: jump at 0 (coefficient of D₃)

    Returns
    -------
    tuple[KlyachkoBundle, int, int]
        (bundle, a, b) where bundle is O(a,b) on P¹×P¹.
    """
    a = draw(st.integers(min_value=-5, max_value=5))
    b = draw(st.integers(min_value=-5, max_value=5))

    fan = fan_P1xP1()
    rank = 1
    filtrations = {
        0: KlyachkoFiltration(rank, {a: np.array([[1.0]])}),
        1: KlyachkoFiltration(rank, {0: np.array([[1.0]])}),
        2: KlyachkoFiltration(rank, {b: np.array([[1.0]])}),
        3: KlyachkoFiltration(rank, {0: np.array([[1.0]])}),
    }
    bundle = KlyachkoBundle(fan, rank, filtrations)
    return bundle, a, b


@st.composite
def line_bundle_P2_strategy(draw):
    """Generate a random line bundle O(a) on P².

    A line bundle on P² has rank 1 and is determined by a single integer a.
    The standard divisor representative is a·D₀ + 0·D₁ + 0·D₂, giving
    filtration jump indices:
      - Ray 0: jump at a
      - Ray 1: jump at 0
      - Ray 2: jump at 0

    Since D₀ = D₁ = D₂ = H on P², c₁ = a·H.

    Returns
    -------
    tuple[KlyachkoBundle, int]
        (bundle, a) where bundle is O(a) on P².
    """
    a = draw(st.integers(min_value=-5, max_value=5))

    fan = fan_P2()
    rank = 1
    filtrations = {
        0: KlyachkoFiltration(rank, {a: np.array([[1.0]])}),
        1: KlyachkoFiltration(rank, {0: np.array([[1.0]])}),
        2: KlyachkoFiltration(rank, {0: np.array([[1.0]])}),
    }
    bundle = KlyachkoBundle(fan, rank, filtrations)
    return bundle, a


# Feature: toric-stability, Property 4: Line bundle Chern class
@given(data=line_bundle_P1xP1_strategy())
@settings(max_examples=100)
def test_line_bundle_chern_class_P1xP1(data):
    """Property 4: Line bundle Chern class (P¹×P¹).

    For any line bundle O(a,b) on P¹×P¹, the first Chern class should be
    c₁ = aH₁ + bH₂, i.e., deg1 = [a, b] in the (H₁, H₂) basis.

    The second Chern class of a line bundle is always 0.

    **Validates: Requirements 3.1**
    """
    bundle, a, b = data

    chern = compute_chern_class(bundle)

    # c₀ = 1 always
    assert chern.deg0 == Fraction(1), (
        f"c₀ should be 1, got {chern.deg0} for O({a},{b})"
    )

    # c₁ = aH₁ + bH₂
    expected_c1 = [Fraction(a), Fraction(b)]
    assert chern.deg1 == expected_c1, (
        f"c₁ should be {expected_c1} for O({a},{b}), got {chern.deg1}"
    )

    # c₂ = 0 for any line bundle (rank 1)
    assert chern.deg2 == Fraction(0), (
        f"c₂ should be 0 for line bundle O({a},{b}), got {chern.deg2}"
    )


# Feature: toric-stability, Property 4: Line bundle Chern class
@given(data=line_bundle_P2_strategy())
@settings(max_examples=100)
def test_line_bundle_chern_class_P2(data):
    """Property 4: Line bundle Chern class (P²).

    For any line bundle O(a) on P², the first Chern class should be
    c₁ = aH, i.e., deg1 = [a] in the H basis.

    The second Chern class of a line bundle is always 0.

    **Validates: Requirements 3.1**
    """
    bundle, a = data

    chern = compute_chern_class(bundle)

    # c₀ = 1 always
    assert chern.deg0 == Fraction(1), (
        f"c₀ should be 1, got {chern.deg0} for O({a})"
    )

    # c₁ = aH
    expected_c1 = [Fraction(a)]
    assert chern.deg1 == expected_c1, (
        f"c₁ should be {expected_c1} for O({a}), got {chern.deg1}"
    )

    # c₂ = 0 for any line bundle (rank 1)
    assert chern.deg2 == Fraction(0), (
        f"c₂ should be 0 for line bundle O({a}), got {chern.deg2}"
    )


# ---------------------------------------------------------------------------
# Property 7: Candidate subspace set is closed under lattice operations
# ---------------------------------------------------------------------------

from toric_stability import generate_candidate_subspaces, _subspace_in_list


# Feature: toric-stability, Property 7: Candidate subspace set is closed under lattice operations
@given(bundle=bundle_direct_sum_P1xP1_strategy())
@settings(max_examples=100)
def test_candidate_subspace_lattice_closure(bundle):
    """Property 7: Candidate subspace set is closed under lattice operations.

    For any KlyachkoBundle, the set of candidate subspaces returned by
    `generate_candidate_subspaces` is closed under pairwise intersection
    and sum: for any two candidates A, B in the set, if A∩B is nonzero
    it's in the set, and if A+B is proper it's in the set.

    **Validates: Requirements 5.3**
    """
    n = bundle.rank
    candidates = generate_candidate_subspaces(bundle)

    # For every pair of candidates, check lattice closure
    for i in range(len(candidates)):
        for j in range(i + 1, len(candidates)):
            A = candidates[i]
            B = candidates[j]

            # Check intersection: if dim(A∩B) > 0, it should be in the set
            inter = intersect_subspaces(A, B, n)
            dim_inter = subspace_dim(inter, n)
            if dim_inter > 0 and dim_inter < n:
                assert _subspace_in_list(inter, candidates, n), (
                    f"Lattice closure violated: A∩B (dim={dim_inter}) not in candidate set. "
                    f"A has dim {subspace_dim(A, n)}, B has dim {subspace_dim(B, n)}."
                )

            # Check sum: if dim(A+B) < rank, it should be in the set
            s = sum_subspaces(A, B, n)
            dim_sum = subspace_dim(s, n)
            if dim_sum > 0 and dim_sum < n:
                assert _subspace_in_list(s, candidates, n), (
                    f"Lattice closure violated: A+B (dim={dim_sum}) not in candidate set. "
                    f"A has dim {subspace_dim(A, n)}, B has dim {subspace_dim(B, n)}."
                )


def test_candidate_subspace_lattice_closure_tangent_P2():
    """Fixed example: lattice closure for TP² candidate subspaces.

    The tangent bundle of P² has 3 distinct 1-dimensional candidate
    subspaces (span{e₂}, span{e₁}, span{(1,1)}). Since rank=2, all
    pairwise intersections are 0-dimensional (not proper nonzero) and
    all pairwise sums are 2-dimensional (full space), so the closure
    condition is trivially satisfied. This test verifies the function
    produces the expected candidates and that the closure property holds.

    **Validates: Requirements 5.3**
    """
    bundle = bundle_tangent_P2()
    n = bundle.rank
    candidates = generate_candidate_subspaces(bundle)

    # TP² should have at least 3 distinct 1-dim candidate subspaces
    assert len(candidates) >= 3, (
        f"Expected at least 3 candidate subspaces for TP², got {len(candidates)}"
    )

    # Verify all candidates are proper nonzero
    for S in candidates:
        dim_S = subspace_dim(S, n)
        assert 0 < dim_S < n, (
            f"Candidate subspace has invalid dimension {dim_S} (rank={n})"
        )

    # Verify lattice closure for all pairs
    for i in range(len(candidates)):
        for j in range(i + 1, len(candidates)):
            A = candidates[i]
            B = candidates[j]

            # Check intersection
            inter = intersect_subspaces(A, B, n)
            dim_inter = subspace_dim(inter, n)
            if dim_inter > 0 and dim_inter < n:
                assert _subspace_in_list(inter, candidates, n), (
                    f"Lattice closure violated for TP²: A∩B (dim={dim_inter}) "
                    f"not in candidate set."
                )

            # Check sum
            s = sum_subspaces(A, B, n)
            dim_sum = subspace_dim(s, n)
            if dim_sum > 0 and dim_sum < n:
                assert _subspace_in_list(s, candidates, n), (
                    f"Lattice closure violated for TP²: A+B (dim={dim_sum}) "
                    f"not in candidate set."
                )


# ---------------------------------------------------------------------------
# Property 8: Generic subspace slope formula
# ---------------------------------------------------------------------------

from toric_stability import generic_subspace_slope, compute_h_weights, compute_mu


@st.composite
def direct_sum_P1xP1_with_ample_H(draw):
    """Generate a random O(a1,b1)⊕O(a2,b2) bundle on P¹×P¹ with ample H.

    Returns
    -------
    tuple[KlyachkoBundle, list[Fraction], int, int, int, int]
        (bundle, H, a1, b1, a2, b2) where H = [Fraction(h1), Fraction(h2)]
        with h1, h2 positive integers.
    """
    a1 = draw(st.integers(min_value=-3, max_value=3))
    b1 = draw(st.integers(min_value=-3, max_value=3))
    a2 = draw(st.integers(min_value=-3, max_value=3))
    b2 = draw(st.integers(min_value=-3, max_value=3))
    h1 = draw(st.integers(min_value=1, max_value=5))
    h2 = draw(st.integers(min_value=1, max_value=5))

    bundle = bundle_direct_sum_P1xP1(a1, b1, a2, b2)
    H = [Fraction(h1), Fraction(h2)]

    return bundle, H, a1, b1, a2, b2


# Feature: toric-stability, Property 8: Generic subspace slope formula
@given(data=direct_sum_P1xP1_with_ample_H())
@settings(max_examples=100)
def test_generic_subspace_slope_formula(data):
    """Property 8: Generic subspace slope formula.

    For a rank-2 direct sum O(a1,b1)⊕O(a2,b2) on P¹×P¹ with ample H,
    the generic subspace slope for d=1 should equal:
        (1/d) · Σ_ρ h_ρ · Σ_i i · (max(0, d + dim E^ρ(i) - r) - max(0, d + dim E^ρ(i+1) - r))

    We independently compute this formula and verify it matches the
    implementation in generic_subspace_slope.

    **Validates: Requirements 5.4**
    """
    bundle, H, a1, b1, a2, b2 = data
    r = bundle.rank  # 2
    d = 1  # Only valid d for rank 2

    # Compute using the implementation
    computed_slope = generic_subspace_slope(bundle, H, d)

    # Independently compute the expected slope using the formula
    h_weights = compute_h_weights(bundle, H)
    expected_total = Fraction(0)

    for ray_idx in range(bundle.fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        support = filt.support()

        if len(support) == 0:
            continue

        for i in range(support.start, support.stop + 1):
            dim_Ei = subspace_dim(filt.filtration_at(i), r)
            dim_Eip1 = subspace_dim(filt.filtration_at(i + 1), r)

            # Generic formula: dim(W ∩ E^ρ(i)) = max(0, d + dim E^ρ(i) - r)
            generic_dim_i = max(0, d + dim_Ei - r)
            generic_dim_ip1 = max(0, d + dim_Eip1 - r)

            gr_generic_i = generic_dim_i - generic_dim_ip1

            if gr_generic_i != 0:
                expected_total += h_weights[ray_idx] * Fraction(i) * Fraction(gr_generic_i)

    expected_slope = expected_total / Fraction(d)

    assert computed_slope == expected_slope, (
        f"Generic subspace slope mismatch for O({a1},{b1})⊕O({a2},{b2}) with H={H}: "
        f"computed={computed_slope}, expected={expected_slope}"
    )


# ---------------------------------------------------------------------------
# Unit tests for stability/semistability checks (Task 6.6)
# ---------------------------------------------------------------------------

from toric_stability import is_stable, is_semistable, find_destabilizing_subspace


class TestStabilityChecks:
    """Unit tests for is_stable, is_semistable, and find_destabilizing_subspace."""

    def test_stable_TP2(self):
        """TP² is stable w.r.t. H=[Fraction(1)].

        The tangent bundle of P² is known to be stable with respect to
        the hyperplane class H. This is a classical result in algebraic
        geometry.

        **Validates: Requirements 5.5**
        """
        bundle = bundle_tangent_P2()
        H = [Fraction(1)]
        assert is_stable(bundle, H), "TP² should be stable w.r.t. H"

    def test_semistable_TP2(self):
        """TP² is also semistable w.r.t. H (stability implies semistability)."""
        bundle = bundle_tangent_P2()
        H = [Fraction(1)]
        assert is_semistable(bundle, H), "TP² should be semistable w.r.t. H"

    def test_no_destabilizing_TP2(self):
        """TP² has no destabilizing subspace w.r.t. H."""
        bundle = bundle_tangent_P2()
        H = [Fraction(1)]
        result = find_destabilizing_subspace(bundle, H)
        assert result is None, (
            f"TP² should have no destabilizing subspace, got {result}"
        )

    def test_unstable_O10_O00_P1xP1(self):
        """O(1,0)⊕O(0,0) on P¹×P¹ is not stable w.r.t. any ample H.

        The line subbundle O(1,0) has slope h₁ (from H·D₀ = h₁) while
        the full bundle has slope h₁/2. Since h₁ > h₁/2 for positive h₁,
        the subbundle destabilizes.

        **Validates: Requirements 5.6**
        """
        bundle = bundle_direct_sum_P1xP1(1, 0, 0, 0)
        # Test with H = [1, 1] (ample on P¹×P¹)
        H = [Fraction(1), Fraction(1)]
        assert not is_stable(bundle, H), (
            "O(1,0)⊕O(0,0) should not be stable w.r.t. H=[1,1]"
        )

    def test_unstable_O10_O00_various_H(self):
        """O(1,0)⊕O(0,0) is not stable for various ample H on P¹×P¹."""
        bundle = bundle_direct_sum_P1xP1(1, 0, 0, 0)
        # Test several ample classes
        for h1, h2 in [(1, 1), (2, 1), (1, 3), (5, 2)]:
            H = [Fraction(h1), Fraction(h2)]
            assert not is_stable(bundle, H), (
                f"O(1,0)⊕O(0,0) should not be stable w.r.t. H=[{h1},{h2}]"
            )

    def test_not_semistable_O10_O00(self):
        """O(1,0)⊕O(0,0) on P¹×P¹ is not semistable w.r.t. H=[1,1].

        The slopes are different (μ(O(1,0)) > μ(E)), so it's not even
        semistable.
        """
        bundle = bundle_direct_sum_P1xP1(1, 0, 0, 0)
        H = [Fraction(1), Fraction(1)]
        assert not is_semistable(bundle, H), (
            "O(1,0)⊕O(0,0) should not be semistable w.r.t. H=[1,1]"
        )

    def test_destabilizing_subspace_O10_O00(self):
        """find_destabilizing_subspace returns a subspace for O(1,0)⊕O(0,0)."""
        bundle = bundle_direct_sum_P1xP1(1, 0, 0, 0)
        H = [Fraction(1), Fraction(1)]
        W = find_destabilizing_subspace(bundle, H)
        assert W is not None, (
            "Should find a destabilizing subspace for O(1,0)⊕O(0,0)"
        )
        # The destabilizing subspace should be 1-dimensional (a line subbundle)
        dim_W = subspace_dim(W, bundle.rank)
        assert dim_W == 1, (
            f"Destabilizing subspace should be 1-dimensional, got dim={dim_W}"
        )
        # Verify it actually destabilizes
        from toric_stability import compute_mu, compute_mu_total
        mu_W = compute_mu(bundle, H, W)
        mu_E = compute_mu_total(bundle, H)
        assert mu_W > mu_E, (
            f"Returned subspace should destabilize: μ(W)={mu_W} should be > μ(E)={mu_E}"
        )

    def test_equal_slope_semistable(self):
        """O(1,1)⊕O(1,1) on P¹×P¹ is semistable (equal slopes)."""
        bundle = bundle_direct_sum_P1xP1(1, 1, 1, 1)
        H = [Fraction(1), Fraction(1)]
        assert is_semistable(bundle, H), (
            "O(1,1)⊕O(1,1) should be semistable (equal slopes)"
        )

    def test_equal_slope_not_stable(self):
        """O(1,1)⊕O(1,1) on P¹×P¹ is NOT stable (equal slopes, not strict)."""
        bundle = bundle_direct_sum_P1xP1(1, 1, 1, 1)
        H = [Fraction(1), Fraction(1)]
        # For a direct sum of identical line bundles, the subbundle has
        # the same slope as the full bundle, so it's semistable but not stable
        assert not is_stable(bundle, H), (
            "O(1,1)⊕O(1,1) should not be stable (equal slopes means not strictly stable)"
        )

    def test_semistable_equal_H_dot_D(self):
        """O(2,1)⊕O(1,2) on P¹×P¹ is semistable w.r.t. H=[1,1].

        Both line bundles have slope (2+1)/2 * h_weights... Let's check:
        With H=[1,1], h_ρ = H·D_ρ = 1 for all rays.
        μ(O(2,1)) = 2+1 = 3, μ(O(1,2)) = 1+2 = 3, μ(E) = (3+3)/2 = 3.
        Equal slopes → semistable.
        """
        bundle = bundle_direct_sum_P1xP1(2, 1, 1, 2)
        H = [Fraction(1), Fraction(1)]
        assert is_semistable(bundle, H), (
            "O(2,1)⊕O(1,2) should be semistable w.r.t. H=[1,1] (equal slopes)"
        )

# ---------------------------------------------------------------------------
# Property 6: Equal-slope direct sums are semistable
# ---------------------------------------------------------------------------

from hypothesis import assume


@st.composite
def equal_slope_direct_sum_P1xP1(draw):
    """Generate O(a1,b1)⊕O(a2,b2) on P¹×P¹ with equal slopes w.r.t. ample H.

    On P¹×P¹ with H = [h1, h2] (h1, h2 > 0):
      - h_0 = h_1 = H·D_0 = H·H1 = h2
      - h_2 = h_3 = H·D_2 = H·H2 = h1
      - μ(O(a,b)) = h2*a + h1*b  (using standard representative a·D_0 + b·D_2)

    Equal slope condition: h2*a1 + h1*b1 = h2*a2 + h1*b2
    Solving for b2: b2 = (h2*(a1 - a2) + h1*b1) / h1

    We filter to cases where b2 is an integer.

    Returns
    -------
    tuple[KlyachkoBundle, list[Fraction], int, int, int, int, int, int]
        (bundle, H, a1, b1, a2, b2, h1, h2)
    """
    h1 = draw(st.integers(min_value=1, max_value=5))
    h2 = draw(st.integers(min_value=1, max_value=5))
    a1 = draw(st.integers(min_value=-3, max_value=3))
    b1 = draw(st.integers(min_value=-3, max_value=3))
    a2 = draw(st.integers(min_value=-3, max_value=3))

    # Equal slope: h2*a1 + h1*b1 = h2*a2 + h1*b2
    # => b2 = (h2*(a1 - a2) + h1*b1) / h1
    numerator = h2 * (a1 - a2) + h1 * b1
    assume(numerator % h1 == 0)  # filter to integer b2
    b2 = numerator // h1

    bundle = bundle_direct_sum_P1xP1(a1, b1, a2, b2)
    H = [Fraction(h1), Fraction(h2)]
    return bundle, H, a1, b1, a2, b2, h1, h2


# Feature: toric-stability, Property 6: Equal-slope direct sums are semistable
@given(data=equal_slope_direct_sum_P1xP1())
@settings(max_examples=100)
def test_equal_slope_direct_sums_are_semistable(data):
    """Property 6: Equal-slope direct sums are semistable.

    For O(a1,b1)⊕O(a2,b2) on P¹×P¹ with ample H = [h1, h2], if the two
    line bundles have equal slope (h2*a1 + h1*b1 = h2*a2 + h1*b2), then
    the direct sum is semistable with respect to H.

    This follows from Klyachko's criterion: for a direct sum of equal-slope
    line bundles, every candidate subspace achieves slope ≤ μ(E) since the
    only rank-1 subbundles are the summands themselves, which have equal slope.

    **Validates: Requirements 5.1, 5.2**
    """
    bundle, H, a1, b1, a2, b2, h1, h2 = data

    assert is_semistable(bundle, H), (
        f"Equal-slope direct sum O({a1},{b1})⊕O({a2},{b2}) should be semistable "
        f"w.r.t. H=[{h1},{h2}]. "
        f"Slopes: μ₁ = {h2}*{a1} + {h1}*{b1} = {h2*a1 + h1*b1}, "
        f"μ₂ = {h2}*{a2} + {h1}*{b2} = {h2*a2 + h1*b2}"
    )


# ---------------------------------------------------------------------------
# Property 11: Serialization round-trip
# ---------------------------------------------------------------------------

from toric_stability import bundle_to_dict, bundle_from_dict


# Feature: toric-stability, Property 11: Serialization round-trip
@given(bundle=bundle_direct_sum_P1xP1_strategy())
@settings(max_examples=100)
def test_serialization_round_trip(bundle):
    """Property 11: Serialization round-trip.

    For any valid KlyachkoBundle b:
        bundle_to_dict(bundle_from_dict(bundle_to_dict(b))) == bundle_to_dict(b)

    This verifies that serialization followed by deserialization and
    re-serialization produces an equivalent dict, confirming that no
    information is lost or corrupted in the round-trip.

    **Validates: Requirements 7.1, 7.2, 7.3**
    """
    # First serialization
    d1 = bundle_to_dict(bundle)

    # Deserialize and re-serialize
    reconstructed = bundle_from_dict(d1)
    d2 = bundle_to_dict(reconstructed)

    assert d1 == d2, (
        f"Serialization round-trip failed:\n"
        f"  First serialization:  {d1}\n"
        f"  After round-trip:     {d2}"
    )


def test_serialization_round_trip_tangent_P2():
    """Fixed example: serialization round-trip for TP².

    Verifies the round-trip property on the tangent bundle of P²,
    which uses a different fan structure (P²) than the randomized tests
    (P¹×P¹).

    **Validates: Requirements 7.1, 7.2, 7.3**
    """
    bundle = bundle_tangent_P2()

    # First serialization
    d1 = bundle_to_dict(bundle)

    # Deserialize and re-serialize
    reconstructed = bundle_from_dict(d1)
    d2 = bundle_to_dict(reconstructed)

    assert d1 == d2, (
        f"Serialization round-trip failed for TP²:\n"
        f"  First serialization:  {d1}\n"
        f"  After round-trip:     {d2}"
    )


# ---------------------------------------------------------------------------
# Cross-validation tests with check_destabilizing.py (Task 9.1)
# ---------------------------------------------------------------------------

from toric_stability import bundle_from_check_destabilizing_params

# check_destabilizing.py vive en una SUBCARPETA: sin anadirla a
# sys.path esta importacion fallaba y pytest no podia ni recoger
# el fichero, con lo que caia la suite entera.
import os as _os  # noqa: E402
import sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)),
    "primera iteracion de busqueda fv toricos estables"))
from check_destabilizing import has_destabilizing_subbundle, compute_chern  # noqa: E402


class TestCrossValidation:
    """Cross-validation tests comparing toric_stability.py with check_destabilizing.py.

    These tests build rank-2 bundles on P¹×P¹ using the check_destabilizing.py
    parametrization, convert them to KlyachkoBundle objects, and verify:
    - No destabilizing subbundle → semistable
    - Destabilizing subbundle → not stable

    **Validates: Requirements 6.1, 6.2, 6.3**
    """

    def test_helper_O10_O00_matches_direct_sum(self):
        """Verify bundle_from_check_destabilizing_params produces correct filtrations.

        O(1,0)⊕O(0,0) corresponds to:
          ray 0: jumps at (1,1) — e1 drops at 1, e2 drops at 0... 
          Actually for O(1,0)⊕O(0,0):
            ray 0: α₁=1 (O(1,0)), α₂=0 (O(0,0)) → e₂ drops at 0, e₁ survives to 1
            ray 1: α₁=0, α₂=0 → both drop at 0
            ray 2: α₁=0, α₂=0 → both drop at 0
            ray 3: α₁=0, α₂=0 → both drop at 0

        In check_destabilizing params: i_f=0, i_pf=1, i_mf=0, i_pmf=0,
        i_s=0, i_ps=0, i_ms=0, i_pms=0.
        Ray 0 has intermediate step with L = span{e1} (label 0).
        """
        # O(1,0)⊕O(0,0): e1 has jump at 1 on ray 0, e2 has jump at 0 on ray 0
        # In check_destabilizing: i_f=0, i_pf=1, subspace for ray 0 = e1 = label 0
        bundle = bundle_from_check_destabilizing_params(
            i_f=0, i_pf=1,
            i_mf=0, i_pmf=0,
            i_s=0, i_ps=0,
            i_ms=0, i_pms=0,
            subspaces={0: 0},  # ray 0 intermediate is e1
        )
        assert bundle.rank == 2
        assert bundle.fan.num_rays() == 4

        # Verify filtration at ray 0: E^0(0) = C², E^0(1) = span{e1}, E^0(2) = 0
        filt0 = bundle.filtrations[0]
        dim_at_0 = subspace_dim(filt0.filtration_at(0), 2)
        dim_at_1 = subspace_dim(filt0.filtration_at(1), 2)
        dim_at_2 = subspace_dim(filt0.filtration_at(2), 2)
        assert dim_at_0 == 2, f"E^0(0) should be C², got dim {dim_at_0}"
        assert dim_at_1 == 1, f"E^0(1) should be 1-dim, got dim {dim_at_1}"
        assert dim_at_2 == 0, f"E^0(2) should be 0, got dim {dim_at_2}"

    def test_destabilizing_O10_O00(self):
        """O(1,0)⊕O(0,0) has a destabilizing subbundle and is not stable.

        check_destabilizing.py identifies a destabilizing line subbundle
        (the O(1,0) factor). The Stability_Checker should confirm not stable.

        **Validates: Requirements 6.2**
        """
        i_f, i_pf = 0, 1
        i_mf, i_pmf = 0, 0
        i_s, i_ps = 0, 0
        i_ms, i_pms = 0, 0
        subspaces = {0: 0}  # ray 0 intermediate is e1

        # Verify check_destabilizing finds it destabilizing
        a, b = 1, 1
        c1h1, c1h2, c2_val = compute_chern(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
        has_destab, _, _, _ = has_destabilizing_subbundle(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
            subspaces, a, b, c1h1, c1h2
        )
        assert has_destab, "check_destabilizing should find O(1,0)⊕O(0,0) destabilizing"

        # Now convert to KlyachkoBundle and verify not stable
        # H = a*l + b*m in check_destabilizing maps to H = [a, b] in toric_stability
        # because h_ρ for f-rays = h2 = b and h_ρ for s-rays = h1 = a
        bundle = bundle_from_check_destabilizing_params(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
        )
        H = [Fraction(a), Fraction(b)]
        assert not is_stable(bundle, H), (
            f"Bundle with destabilizing subbundle should not be stable. "
            f"Jumps: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
            f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms}), subspaces={subspaces}"
        )

    def test_destabilizing_O20_O00(self):
        """O(2,0)⊕O(0,0) has a destabilizing subbundle.

        Even more obviously unstable: the O(2,0) factor has much larger slope.

        **Validates: Requirements 6.2**
        """
        # O(2,0)⊕O(0,0): ray 0 jumps at (0, 2), ray 1 jumps at (0,0),
        # ray 2 jumps at (0,0), ray 3 jumps at (0,0)
        i_f, i_pf = 0, 2
        i_mf, i_pmf = 0, 0
        i_s, i_ps = 0, 0
        i_ms, i_pms = 0, 0
        subspaces = {0: 0}

        a, b = 1, 1
        c1h1, c1h2, c2_val = compute_chern(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
        has_destab, _, _, _ = has_destabilizing_subbundle(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
            subspaces, a, b, c1h1, c1h2
        )
        assert has_destab, "check_destabilizing should find O(2,0)⊕O(0,0) destabilizing"

        bundle = bundle_from_check_destabilizing_params(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
        )
        H = [Fraction(a), Fraction(b)]
        assert not is_stable(bundle, H), (
            f"O(2,0)⊕O(0,0) should not be stable"
        )

    def test_no_destabilizing_stable_bundle(self):
        """Bundle with all different subspaces, no destabilizing subbundle → stable.

        A rank-2 bundle on P¹×P¹ with symmetric jumps (0,1)/(-1,0) on each
        pair of opposite rays and all 4 rays using different intermediate
        subspaces. With c1=(0,0), no toric line subbundle achieves positive
        slope, so check_destabilizing finds no destabilizing subbundle.
        The Stability_Checker should confirm it is both stable and semistable.

        **Validates: Requirements 6.1**
        """
        i_f, i_pf = 0, 1
        i_mf, i_pmf = -1, 0
        i_s, i_ps = 0, 1
        i_ms, i_pms = -1, 0
        subspaces = {0: 0, 1: 1, 2: 2, 3: 3}  # All different subspaces

        a, b = 1, 1
        c1h1, c1h2, c2_val = compute_chern(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
        has_destab, _, _, _ = has_destabilizing_subbundle(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
            subspaces, a, b, c1h1, c1h2
        )
        assert not has_destab, (
            "check_destabilizing should find no destabilizing subbundle for this bundle"
        )

        bundle = bundle_from_check_destabilizing_params(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
        )
        H = [Fraction(a), Fraction(b)]
        assert is_semistable(bundle, H), (
            f"Bundle with no destabilizing subbundle should be semistable. "
            f"Jumps: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
            f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms}), subspaces={subspaces}"
        )
        assert is_stable(bundle, H), (
            f"Bundle with no destabilizing subbundle should be stable. "
            f"Jumps: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
            f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms}), subspaces={subspaces}"
        )

    def test_no_destabilizing_stable_various_H(self):
        """Stable bundle remains stable for various ample H values.

        The same symmetric bundle with all different subspaces should be
        stable for multiple ample divisors, since no line subbundle can
        achieve positive slope when c1=(0,0).

        **Validates: Requirements 6.1**
        """
        i_f, i_pf = 0, 1
        i_mf, i_pmf = -1, 0
        i_s, i_ps = 0, 1
        i_ms, i_pms = -1, 0
        subspaces = {0: 0, 1: 1, 2: 2, 3: 3}

        for a, b in [(1, 1), (2, 1), (1, 2), (3, 2)]:
            c1h1, c1h2, c2_val = compute_chern(
                i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
            )
            has_destab, _, _, _ = has_destabilizing_subbundle(
                i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
                subspaces, a, b, c1h1, c1h2
            )
            assert not has_destab, (
                f"check_destabilizing should find no destabilizing for H=({a},{b})"
            )

            bundle = bundle_from_check_destabilizing_params(
                i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
            )
            H = [Fraction(a), Fraction(b)]
            assert is_semistable(bundle, H), (
                f"Bundle with no destabilizing subbundle should be semistable at H=[{a},{b}]. "
                f"Jumps: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
                f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms}), subspaces={subspaces}"
            )

    def test_destabilizing_with_shared_subspace(self):
        """Bundle with shared subspace that creates a destabilizing subbundle.

        If rays 0 and 1 share the same intermediate subspace L, a line L
        can achieve m_f = i'_f and m_{-f} = i'_{-f}, giving a larger D·H.

        Example: i_f=0, i_pf=2, i_mf=0, i_pmf=1, subspaces={0:0, 1:0}
        (both share label 0 = e1). Then line L=e1 gets:
          m_f = i_pf = 2, m_{-f} = i_pmf = 1, m_s = 0, m_{-s} = 0
          D·H = b*(2+1) + a*(0+0) = 3b
          c1·H = b*c1h1 + a*c1h2
        Need 2*3b >= b*c1h1 + a*c1h2 for destabilizing.

        **Validates: Requirements 6.2**
        """
        i_f, i_pf = 0, 2
        i_mf, i_pmf = 0, 1
        i_s, i_ps = 0, 0
        i_ms, i_pms = 0, 0
        subspaces = {0: 0, 1: 0}  # Both rays 0,1 share label 0 (e1)

        a, b = 1, 1
        c1h1, c1h2, c2_val = compute_chern(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
        has_destab, L, ms, dh = has_destabilizing_subbundle(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
            subspaces, a, b, c1h1, c1h2
        )
        assert has_destab, (
            f"check_destabilizing should find destabilizing subbundle. "
            f"c1=({c1h1},{c1h2}), L={L}, ms={ms}, dh={dh}"
        )

        bundle = bundle_from_check_destabilizing_params(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
        )
        H = [Fraction(a), Fraction(b)]
        assert not is_stable(bundle, H), (
            f"Bundle with destabilizing subbundle should not be stable. "
            f"Jumps: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
            f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms}), subspaces={subspaces}"
        )

    def test_cross_validation_reports_contradiction(self):
        """Verify test infrastructure can report contradictions.

        Tests that when we construct a bundle and check both systems,
        we get specific bundle data in assertion messages. This is a
        meta-test ensuring requirement 6.3 (reporting contradictions) is met.

        **Validates: Requirements 6.3**
        """
        # Use a known-good case (no contradiction expected)
        i_f, i_pf = 1, 1
        i_mf, i_pmf = 0, 0
        i_s, i_ps = 1, 1
        i_ms, i_pms = 0, 0
        subspaces = {}

        a, b = 2, 3
        c1h1, c1h2, c2_val = compute_chern(i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces)
        has_destab, _, _, _ = has_destabilizing_subbundle(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
            subspaces, a, b, c1h1, c1h2
        )

        bundle = bundle_from_check_destabilizing_params(
            i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
        )
        H = [Fraction(a), Fraction(b)]

        if not has_destab:
            # check_destabilizing says no destabilizing → should be semistable
            result = is_semistable(bundle, H)
            assert result, (
                f"CONTRADICTION: check_destabilizing finds no destabilizing subbundle "
                f"but Stability_Checker says not semistable.\n"
                f"  Bundle: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
                f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms})\n"
                f"  Subspaces: {subspaces}\n"
                f"  H = {H}, c1=({c1h1},{c1h2}), c2={c2_val}"
            )
        else:
            # check_destabilizing says destabilizing → should not be stable
            result = is_stable(bundle, H)
            assert not result, (
                f"CONTRADICTION: check_destabilizing finds a destabilizing subbundle "
                f"but Stability_Checker says stable.\n"
                f"  Bundle: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
                f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms})\n"
                f"  Subspaces: {subspaces}\n"
                f"  H = {H}, c1=({c1h1},{c1h2}), c2={c2_val}"
            )

    def test_destabilizing_various_H(self):
        """Destabilizing detection is consistent across different ample H values.

        Tests the same bundle with multiple ample divisors to ensure
        cross-validation holds for different polarizations.

        **Validates: Requirements 6.2**
        """
        i_f, i_pf = 0, 1
        i_mf, i_pmf = 0, 0
        i_s, i_ps = 0, 0
        i_ms, i_pms = 0, 0
        subspaces = {0: 0}

        for a, b in [(1, 1), (1, 2), (2, 1), (3, 2)]:
            c1h1, c1h2, c2_val = compute_chern(
                i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
            )
            has_destab, _, _, _ = has_destabilizing_subbundle(
                i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
                subspaces, a, b, c1h1, c1h2
            )
            bundle = bundle_from_check_destabilizing_params(
                i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
            )
            H = [Fraction(a), Fraction(b)]

            if has_destab:
                assert not is_stable(bundle, H), (
                    f"CONTRADICTION at H=[{a},{b}]: check_destabilizing finds "
                    f"destabilizing subbundle but Stability_Checker says stable.\n"
                    f"  Bundle: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
                    f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms})\n"
                    f"  Subspaces: {subspaces}, c1=({c1h1},{c1h2}), c2={c2_val}"
                )
            else:
                assert is_semistable(bundle, H), (
                    f"CONTRADICTION at H=[{a},{b}]: check_destabilizing finds no "
                    f"destabilizing subbundle but Stability_Checker says not semistable.\n"
                    f"  Bundle: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
                    f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms})\n"
                    f"  Subspaces: {subspaces}, c1=({c1h1},{c1h2}), c2={c2_val}"
                )


# ---------------------------------------------------------------------------
# Strategy for cross-validation property tests (Tasks 9.2, 9.3)
# ---------------------------------------------------------------------------


@st.composite
def check_destabilizing_bundle_strategy(draw):
    """Generate random rank-2 bundles on P¹×P¹ using check_destabilizing.py parametrization.

    Generates jump indices (i_rho, i'_rho) for each of 4 rays with i_rho <= i'_rho,
    subspace configurations for active rays (those with i_rho < i'_rho), and
    ample H parameters a, b > 0.

    Returns
    -------
    tuple
        (i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces, a, b)
    """
    i_f = draw(st.integers(-2, 2))
    i_pf = draw(st.integers(i_f, min(i_f + 2, 2)))
    i_mf = draw(st.integers(-2, 2))
    i_pmf = draw(st.integers(i_mf, min(i_mf + 2, 2)))
    i_s = draw(st.integers(-2, 2))
    i_ps = draw(st.integers(i_s, min(i_s + 2, 2)))
    i_ms = draw(st.integers(-2, 2))
    i_pms = draw(st.integers(i_ms, min(i_ms + 2, 2)))

    # Determine active rays (those with intermediate step)
    active_rays = []
    if i_f < i_pf:
        active_rays.append(0)
    if i_mf < i_pmf:
        active_rays.append(1)
    if i_s < i_ps:
        active_rays.append(2)
    if i_ms < i_pms:
        active_rays.append(3)

    # Generate subspace labels for active rays (0-3)
    subspaces = {}
    for ray in active_rays:
        subspaces[ray] = draw(st.integers(0, 3))

    a = draw(st.integers(1, 3))
    b = draw(st.integers(1, 3))

    return i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces, a, b


# ---------------------------------------------------------------------------
# Property 9: Cross-validation — no destabilizing subbundle implies semistable
# ---------------------------------------------------------------------------


# Feature: toric-stability, Property 9: Cross-validation — no destabilizing subbundle implies semistable
@given(data=check_destabilizing_bundle_strategy())
@settings(max_examples=100, suppress_health_check=[HealthCheck.filter_too_much])
def test_cross_validation_no_destabilizing_implies_semistable(data):
    """Property 9: Cross-validation — no destabilizing subbundle implies semistable.

    For rank-2 bundles on P¹×P¹ where check_destabilizing finds no destabilizing
    line subbundle, confirm the bundle is semistable via the Stability_Checker.

    **Validates: Requirements 6.1**
    """
    i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces, a, b = data

    # Compute Chern classes using check_destabilizing
    c1h1, c1h2, c2_val = compute_chern(
        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
    )

    # Check if there's a destabilizing subbundle
    has_destab, _, _, _ = has_destabilizing_subbundle(
        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
        subspaces, a, b, c1h1, c1h2
    )

    # Only test bundles with no destabilizing subbundle
    assume(not has_destab)

    # Convert to KlyachkoBundle and check semistability
    bundle = bundle_from_check_destabilizing_params(
        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
    )
    H = [Fraction(a), Fraction(b)]

    assert is_semistable(bundle, H), (
        f"CONTRADICTION: check_destabilizing finds no destabilizing subbundle "
        f"but Stability_Checker says not semistable.\n"
        f"  Bundle: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
        f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms})\n"
        f"  Subspaces: {subspaces}\n"
        f"  H = [{a},{b}], c1=({c1h1},{c1h2}), c2={c2_val}"
    )


# ---------------------------------------------------------------------------
# Property 10: Cross-validation — destabilizing subbundle implies not stable
# ---------------------------------------------------------------------------


# Feature: toric-stability, Property 10: Cross-validation — destabilizing subbundle implies not stable
@given(data=check_destabilizing_bundle_strategy())
@settings(max_examples=100)
def test_cross_validation_destabilizing_implies_not_stable(data):
    """Property 10: Cross-validation — destabilizing subbundle implies not stable.

    For rank-2 bundles on P¹×P¹ where check_destabilizing finds a destabilizing
    line subbundle, confirm the bundle is not stable via the Stability_Checker.

    **Validates: Requirements 6.2**
    """
    i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces, a, b = data

    # Compute Chern classes using check_destabilizing
    c1h1, c1h2, c2_val = compute_chern(
        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
    )

    # Check if there's a destabilizing subbundle
    has_destab, L, ms, dh = has_destabilizing_subbundle(
        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms,
        subspaces, a, b, c1h1, c1h2
    )

    # Only test bundles with a destabilizing subbundle
    assume(has_destab)

    # Convert to KlyachkoBundle and check NOT stable
    bundle = bundle_from_check_destabilizing_params(
        i_f, i_pf, i_mf, i_pmf, i_s, i_ps, i_ms, i_pms, subspaces
    )
    H = [Fraction(a), Fraction(b)]

    assert not is_stable(bundle, H), (
        f"CONTRADICTION: check_destabilizing finds a destabilizing subbundle "
        f"but Stability_Checker says stable.\n"
        f"  Bundle: f=({i_f},{i_pf}), -f=({i_mf},{i_pmf}), "
        f"s=({i_s},{i_ps}), -s=({i_ms},{i_pms})\n"
        f"  Subspaces: {subspaces}\n"
        f"  Destabilizing line: L={L}, m_values={ms}, D·H={dh}\n"
        f"  H = [{a},{b}], c1=({c1h1},{c1h2}), c2={c2_val}"
    )
