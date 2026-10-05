# Design Document: toric-stability

## Overview

A self-contained Python module `toric_stability.py` implementing Klyachko's stability criterion for toric vector bundles on smooth complete toric surfaces. The module provides:

1. Data structures for fans (with smoothness verification) and Klyachko filtrations
2. Linear algebra helpers for subspace intersection/sum operations
3. Chern class computation via the Klyachko product formula in a truncated Chow ring
4. Bifiltration theorem implementation for character decomposition at fixed points
5. Stability/semistability checking using Klyachko's criterion with ample divisor weights
6. JSON serialization with round-trip guarantees

The module depends only on `numpy` and the Python standard library. It consolidates and generalizes the functionality currently spread across `chern_klyachko.py` and `check_destabilizing.py` into a single, well-structured module that handles arbitrary rank bundles on arbitrary smooth complete toric surfaces.

## Architecture

```mermaid
graph TD
    A[toric_stability.py] --> B[Fan Layer]
    A --> C[Filtration Layer]
    A --> D[Linear Algebra Helpers]
    A --> E[Chow Ring / Chern Classes]
    A --> F[Bifiltration Theorem]
    A --> G[Stability Checker]
    A --> H[Serialization]

    B --> D
    C --> D
    E --> C
    E --> F
    F --> D
    F --> C
    G --> C
    G --> D
    G --> E
    H --> B
    H --> C
```

The module is organized as a single file with clear internal sections. Dependencies flow downward: the stability checker uses filtrations, linear algebra, and Chern classes; Chern classes use bifiltration data; bifiltration uses filtrations and linear algebra.

## Components and Interfaces

### 1. Fan Data Structure

```python
class Fan:
    """Smooth complete fan for a toric surface.
    
    Attributes:
        rays: list[tuple[int, int]]       # Primitive integer vectors in Z²
        cones: list[tuple[int, int]]      # Pairs of ray indices (counterclockwise order)
        pic_basis: list[str]              # Names for Pic(X) basis elements
        ray_classes: dict[int, list[tuple[Fraction, int]]]
            # D_ρ expressed in pic_basis: ray_index -> [(coeff, basis_index), ...]
        intersect: Callable[[list[Fraction], list[Fraction]], int]
            # Intersection pairing on divisor classes
    """
    
    def __init__(self, rays, cones, pic_basis, ray_classes, intersect):
        ...
    
    def is_smooth(self) -> bool:
        """Check |det(ray_i, ray_j)| == 1 for every maximal cone."""
        ...
    
    def num_rays(self) -> int: ...
    def num_cones(self) -> int: ...
```

### 2. Klyachko Filtration

```python
class KlyachkoFiltration:
    """Decreasing filtration E^ρ(i) for a single ray ρ.
    
    Attributes:
        rank: int                          # Ambient dimension r
        levels: dict[int, np.ndarray]     # i -> row-basis for E^ρ(i)
    
    Convention:
        E^ρ(i) = V  for i ≤ min(keys)
        E^ρ(i) = 0  for i > max(keys)
    """
    
    def __init__(self, rank: int, levels: dict[int, np.ndarray]):
        ...
    
    def filtration_at(self, i: int) -> np.ndarray:
        """Return basis matrix for E^ρ(i)."""
        ...
    
    def support(self) -> range:
        """Range of indices where filtration may jump."""
        ...
    
    def graded_dim(self, i: int) -> int:
        """dim E^ρ(i) - dim E^ρ(i+1)."""
        ...


class KlyachkoBundle:
    """A toric vector bundle specified by fan + filtrations.
    
    Attributes:
        fan: Fan
        rank: int
        filtrations: dict[int, KlyachkoFiltration]  # ray_index -> filtration
    """
    
    def __init__(self, fan: Fan, rank: int, filtrations: dict[int, KlyachkoFiltration]):
        ...
```

### 3. Linear Algebra Helpers

```python
def intersect_subspaces(A: np.ndarray, B: np.ndarray, n: int) -> np.ndarray:
    """Basis for row(A) ∩ row(B) in R^n.
    
    Uses SVD-based null space computation.
    Returns row-echelon basis matrix (may have 0 rows).
    """
    ...

def sum_subspaces(A: np.ndarray, B: np.ndarray, n: int) -> np.ndarray:
    """Basis for row(A) + row(B) in R^n.
    
    Stacks and reduces to row echelon form.
    """
    ...

def subspace_dim(A: np.ndarray, n: int) -> int:
    """Dimension of row-space of A in R^n."""
    ...

def subspace_basis(vectors: np.ndarray, n: int) -> np.ndarray:
    """Row-echelon basis for span of row vectors."""
    ...
```

### 4. Chow Ring (Truncated)

```python
class ChowElement:
    """Element of A*(X) truncated at degree 2.
    
    Represented as:
        deg0: Fraction                    # Scalar part
        deg1: list[Fraction]             # Coefficients in pic_basis
        deg2: Fraction                   # Top degree (single generator on surface)
    
    On a surface, A^2(X) ≅ Z, so deg2 is a single integer.
    Products use the intersection pairing to collapse deg1 × deg1 -> deg2.
    """
    
    def __init__(self, fan: Fan): ...
    def multiply(self, other: 'ChowElement') -> 'ChowElement': ...
    def power(self, m: int) -> 'ChowElement':
        """(1+α)^m = 1 + m·α + m(m-1)/2·α² (exact on surfaces)."""
        ...

def compute_chern_class(bundle: KlyachkoBundle) -> ChowElement:
    """Total Chern class via Klyachko product formula.
    
    c(E) = ∏_σ ∏_{(i,j)} (1 + i·D_ρ₁ + j·D_ρ₂)^{m_σ(i,j)}
         × ∏_ρ ∏_i (1 + i·D_ρ)^{−dim gr^ρ(i)}
    
    Returns ChowElement with c₀=1, c₁ in deg1, c₂ in deg2.
    """
    ...
```

### 5. Bifiltration Theorem

```python
def compute_bifiltration(bundle: KlyachkoBundle, cone_index: int) -> dict[tuple[int,int], int]:
    """Compute multiplicities m_σ(i,j) for cone σ = ⟨ρ₁, ρ₂⟩.
    
    m_σ(i,j) = dim(E^ρ₁(i) ∩ E^ρ₂(j))
             - dim(E^ρ₁(i+1) ∩ E^ρ₂(j))
             - dim(E^ρ₁(i) ∩ E^ρ₂(j+1))
             + dim(E^ρ₁(i+1) ∩ E^ρ₂(j+1))
    
    Returns dict of (i,j) -> m_σ(i,j) for nonzero entries.
    """
    ...

def check_compatibility(bundle: KlyachkoBundle) -> bool:
    """Verify Σ_{i,j} m_σ(i,j) = rank(E) for all cones.
    
    Raises ValueError with cone info if check fails.
    Returns True if all cones pass.
    """
    ...
```

### 6. Stability Checker

```python
def compute_h_weights(bundle: KlyachkoBundle, H: list[Fraction]) -> dict[int, int]:
    """Compute h_ρ = H · D_ρ for each ray ρ.
    
    H is given as coefficients in the pic_basis.
    Uses the fan's intersection pairing.
    """
    ...

def compute_mu(bundle: KlyachkoBundle, H: list[Fraction], W: np.ndarray) -> Fraction:
    """Compute μ_H(W) = (1/dim W) · Σ_ρ h_ρ · Σ_i dim(W ∩ E^ρ(i)).
    
    This is the "slope" of the subspace W.
    """
    ...

def compute_mu_total(bundle: KlyachkoBundle, H: list[Fraction]) -> Fraction:
    """Compute μ_H(E) = (1/rank E) · Σ_ρ h_ρ · Σ_i dim E^ρ(i).
    
    This is the slope of the full bundle.
    """
    ...

def generate_candidate_subspaces(bundle: KlyachkoBundle) -> list[np.ndarray]:
    """Generate candidate destabilizing subspaces.
    
    Algorithm:
    1. Collect all filtration steps E^ρ(i) for all ρ, i
    2. Close under pairwise intersection and sum
    3. Iterate until no new subspaces are generated
    4. Filter to proper nonzero subspaces (0 < dim < rank)
    
    Returns list of basis matrices for candidate subspaces.
    """
    ...

def generic_subspace_slope(bundle: KlyachkoBundle, H: list[Fraction], d: int) -> Fraction:
    """Compute slope of a generic d-dimensional subspace.
    
    For generic W of dimension d:
        dim(W ∩ E^ρ(i)) = max(0, d + dim E^ρ(i) − r)
    
    Returns μ_H(W_generic) for a generic subspace of dimension d.
    """
    ...

def is_stable(bundle: KlyachkoBundle, H: list[Fraction]) -> bool:
    """Check Klyachko stability: μ_H(W) < μ_H(E) for all proper nonzero W.
    
    Tests both candidate subspaces (from filtration lattice) and
    generic subspaces of each dimension 1, ..., r-1.
    """
    ...

def is_semistable(bundle: KlyachkoBundle, H: list[Fraction]) -> bool:
    """Check Klyachko semistability: μ_H(W) ≤ μ_H(E) for all proper nonzero W."""
    ...

def find_destabilizing_subspace(bundle: KlyachkoBundle, H: list[Fraction]) -> Optional[np.ndarray]:
    """If not semistable, return a destabilizing subspace W with μ_H(W) > μ_H(E).
    
    Returns None if bundle is semistable.
    """
    ...
```

### 7. Serialization

```python
def bundle_to_dict(bundle: KlyachkoBundle) -> dict:
    """Serialize a KlyachkoBundle to a JSON-compatible dict.
    
    Format:
    {
        "fan": {
            "rays": [[x, y], ...],
            "cones": [[i, j], ...],
            "pic_basis": ["H1", "H2", ...],
            "ray_classes": {"0": [[num, den, basis_idx], ...], ...},
            "intersect_matrix": [[...], ...]  # symmetric matrix of pairings
        },
        "rank": r,
        "filtrations": {
            "0": {"levels": {"i": [[row], ...], ...}},
            ...
        }
    }
    """
    ...

def bundle_from_dict(d: dict) -> KlyachkoBundle:
    """Deserialize a JSON-compatible dict to a KlyachkoBundle."""
    ...
```

### 8. Convenience Constructors

```python
def fan_P2() -> Fan:
    """Standard fan for P²: rays (1,0), (0,1), (-1,-1); Pic = Z·H."""
    ...

def fan_P1xP1() -> Fan:
    """Standard fan for P¹×P¹: rays (±1,0), (0,±1); Pic = Z·H₁ ⊕ Z·H₂."""
    ...

def bundle_tangent_P2() -> KlyachkoBundle:
    """Tangent bundle TP² with standard filtrations."""
    ...

def bundle_direct_sum_P1xP1(a1: int, b1: int, a2: int, b2: int) -> KlyachkoBundle:
    """O(a1,b1) ⊕ O(a2,b2) on P¹×P¹."""
    ...
```

## Data Models

### Fan

| Field | Type | Description |
|-------|------|-------------|
| `rays` | `list[tuple[int, int]]` | Primitive generators of 1-dimensional cones |
| `cones` | `list[tuple[int, int]]` | Maximal cones as ordered pairs of ray indices |
| `pic_basis` | `list[str]` | Basis names for Pic(X) |
| `ray_classes` | `dict[int, list[tuple[Fraction, int]]]` | D_ρ in pic_basis |
| `intersect` | `Callable` | Intersection pairing function |

### KlyachkoFiltration

| Field | Type | Description |
|-------|------|-------------|
| `rank` | `int` | Ambient vector space dimension |
| `levels` | `dict[int, np.ndarray]` | Jump indices → basis matrices |

### KlyachkoBundle

| Field | Type | Description |
|-------|------|-------------|
| `fan` | `Fan` | The underlying toric surface |
| `rank` | `int` | Bundle rank |
| `filtrations` | `dict[int, KlyachkoFiltration]` | One filtration per ray |

### ChowElement

| Field | Type | Description |
|-------|------|-------------|
| `deg0` | `Fraction` | Degree 0 component (always 1 for Chern class) |
| `deg1` | `list[Fraction]` | Degree 1 coefficients in pic_basis |
| `deg2` | `Fraction` | Degree 2 component (top intersection number) |
| `fan` | `Fan` | Reference to fan for intersection pairing |

### Serialization Format

```json
{
  "fan": {
    "rays": [[1, 0], [0, 1], [-1, -1]],
    "cones": [[0, 1], [1, 2], [2, 0]],
    "pic_basis": ["H"],
    "ray_classes": {
      "0": [[1, 1, 0]],
      "1": [[1, 1, 0]],
      "2": [[1, 1, 0]]
    },
    "intersect_matrix": [[1]]
  },
  "rank": 2,
  "filtrations": {
    "0": {"levels": {"0": [[1.0, 0.0], [0.0, 1.0]], "1": [[1.0, 0.0]]}},
    "1": {"levels": {"0": [[1.0, 0.0], [0.0, 1.0]], "1": [[0.0, 1.0]]}},
    "2": {"levels": {"-1": [[1.0, 0.0], [0.0, 1.0]], "0": [[1.0, 1.0]]}}
  }
}
```


## Correctness Properties

*A property is a characteristic or behavior that should hold true across all valid executions of a system—essentially, a formal statement about what the system should do. Properties serve as the bridge between human-readable specifications and machine-verifiable correctness guarantees.*

### Property 1: Smoothness check equals determinant condition

*For any* fan specified by rays and cones, `is_smooth(fan)` returns True if and only if for every cone (i, j), |det([ray_i, ray_j])| == 1. We can generate random fans (with integer ray vectors in a bounded range) and verify the output matches direct determinant computation.

**Validates: Requirements 1.2**

### Property 2: Filtration monotonicity and boundary convention

*For any* valid KlyachkoFiltration with rank r and any two indices i ≤ j, `dim(filtration_at(i)) ≥ dim(filtration_at(j))`. Additionally, for i ≤ min(keys), `filtration_at(i)` spans all of R^r (dimension r), and for i > max(keys), `filtration_at(i)` has dimension 0.

**Validates: Requirements 2.2, 2.4**

### Property 3: Subspace dimension formula

*For any* two subspaces A, B of R^n (represented as row-basis matrices), `dim(intersect_subspaces(A, B, n)) + dim(sum_subspaces(A, B, n)) == dim(A) + dim(B)`. This is the Grassmann dimension formula.

**Validates: Requirements 2.5**

### Property 4: Line bundle Chern class

*For any* line bundle O(D) on a smooth toric surface (where D = Σ aᵢ Dᵢ), the computed first Chern class c₁ should equal the divisor class D in the Picard group. This tests the Chern computation as a round-trip: constructing a line bundle from a divisor and computing its c₁ recovers the original divisor.

**Validates: Requirements 3.1**

### Property 5: Bifiltration multiplicity sum equals rank

*For any* valid KlyachkoBundle and any maximal cone σ, the sum Σ_{i,j} m_σ(i,j) equals the rank of the bundle. This is the compatibility condition that must hold for all well-defined toric vector bundles.

**Validates: Requirements 4.1, 4.2**

### Property 6: Equal-slope direct sums are semistable

*For any* smooth toric surface, any ample divisor H, and any direct sum of line bundles O(D₁) ⊕ O(D₂) where D₁·H = D₂·H (equal slopes), the bundle should be semistable with respect to H. This follows from Klyachko's criterion since the only candidate subspaces for a direct sum of equal-slope line bundles achieve equality.

**Validates: Requirements 5.1, 5.2**

### Property 7: Candidate subspace set is closed under lattice operations

*For any* KlyachkoBundle, the set of candidate subspaces returned by `generate_candidate_subspaces` is closed under pairwise intersection and sum: for any two candidates A, B in the set, if A∩B is nonzero and A+B is proper, they are also in the set.

**Validates: Requirements 5.3**

### Property 8: Generic subspace slope formula

*For any* KlyachkoBundle with rank r, ample H, and dimension d (1 ≤ d < r), the generic subspace slope equals (1/d) · Σ_ρ h_ρ · Σ_i max(0, d + dim E^ρ(i) − r). We can verify this by constructing bundles where filtration steps are in "general position" and checking that the computed slope of a random subspace matches the generic formula.

**Validates: Requirements 5.4**

### Property 9: Cross-validation — no destabilizing subbundle implies semistable

*For any* rank-2 bundle on P¹×P¹ that `check_destabilizing.py` identifies as having no destabilizing toric line subbundle, the Stability_Checker should confirm the bundle is semistable.

**Validates: Requirements 6.1**

### Property 10: Cross-validation — destabilizing subbundle implies not stable

*For any* rank-2 bundle on P¹×P¹ that `check_destabilizing.py` identifies as having a destabilizing toric line subbundle, the Stability_Checker should confirm the bundle is not stable.

**Validates: Requirements 6.2**

### Property 11: Serialization round-trip

*For any* valid KlyachkoBundle, `bundle_from_dict(bundle_to_dict(bundle))` produces a bundle that, when serialized again, yields a dict equal to the original serialization. That is, `bundle_to_dict(bundle_from_dict(bundle_to_dict(b))) == bundle_to_dict(b)`.

**Validates: Requirements 7.1, 7.2, 7.3**

## Error Handling

| Scenario | Behavior |
|----------|----------|
| Non-smooth fan passed to stability checker | Raise `ValueError("Fan is not smooth")` |
| Filtration rank mismatch with bundle rank | Raise `ValueError("Filtration rank {r1} != bundle rank {r2}")` |
| Missing filtration for a ray | Raise `ValueError("Missing filtration for ray {i}")` |
| Bifiltration compatibility failure | Raise `ValueError("Compatibility check failed for cone {σ}: sum={s} != rank={r}")` |
| Non-ample divisor (h_ρ ≤ 0 for some ρ) | Raise `ValueError("Divisor is not ample: h_ρ={val} for ray {i}")` |
| Singular matrix in linear algebra | Return zero-dimensional subspace (graceful degradation) |
| Deserialization of malformed JSON | Raise `ValueError` with descriptive message |
| Empty filtration levels dict | Treat as trivial bundle (E^ρ(i) = V for all i) |

Numerical tolerance: All rank/dimension computations use SVD with threshold `1e-10` for zero detection. This is sufficient for the integer-coefficient filtrations typical in toric geometry.

## Testing Strategy

### Unit Tests

Unit tests cover specific examples and edge cases:

- `test_is_smooth_P2`: P² fan returns True
- `test_is_smooth_P1xP1`: P¹×P¹ fan returns True
- `test_is_smooth_weighted`: Weighted P² (non-smooth) returns False
- `test_chern_O1m3_O03`: c₁=(1,0), c₂=3 for O(1,−3)⊕O(0,3)
- `test_chern_TP2`: c₁=3H, c₂=3 for TP²
- `test_stable_TP2`: TP² is stable w.r.t. H
- `test_unstable_direct_sum`: O(1,0)⊕O(0,0) is not stable
- `test_compatibility_failure`: Invalid filtration raises error
- `test_serialization_P2`: Round-trip for TP² bundle

### Property-Based Tests

Property-based tests use `hypothesis` (Python PBT library) with minimum 100 examples per property.

Each property test is tagged with a comment:
```python
# Feature: toric-stability, Property N: <property text>
```

**Test configuration:**
- Library: `hypothesis` with `@given` decorator
- Settings: `max_examples=100` minimum per property
- Custom strategies for generating:
  - Random fans (integer rays, valid cone structure)
  - Random filtrations (decreasing subspace chains)
  - Random KlyachkoBundles (consistent fan + filtrations)
  - Random subspaces (as row-basis matrices)
  - Random ample divisors (positive h_ρ weights)

**Generator strategies:**
- `fan_strategy()`: Generate 3-6 rays in Z² with valid cone structure
- `filtration_strategy(rank, num_jumps)`: Generate decreasing chains of subspaces
- `bundle_strategy()`: Combine fan + compatible filtrations
- `subspace_pair_strategy(n)`: Two random subspaces of R^n
- `line_bundle_strategy(fan)`: Random divisor class → line bundle filtrations

### Cross-Validation Tests

A dedicated test module runs `check_destabilizing.py` on a set of rank-2 bundles on P¹×P¹ and compares results with the Stability_Checker. This uses a fixed set of test cases (not randomized) to ensure reproducibility and reasonable runtime.

