# Design Document: Kool Notation Rewrite

## Overview

Standalone Python module (`kool_bundle.py`) implementing toric vector bundles on toric surfaces using Kool's increasing filtration convention. The module provides its own data structure (`KoolBundle`) independent from the existing Klyachko code, computes Chern character/classes via Kool's formula, and includes cross-validation against the existing `toric_stability.py` implementation.

The mathematical relationship is: E_ρ(j) [Kool, increasing] = E^ρ(-j) [Klyachko, decreasing]. This module re-derives all formulas from the increasing perspective and validates numerically.

## Architecture

```mermaid
graph TD
    A[Fan] --> B[KoolFiltration]
    B --> C[KoolBundle]
    C --> D[chern_character]
    C --> E[chern_classes]
    C --> F[double_dual]
    C --> G[to_klyachko / from_klyachko]
    G --> H[Cross-Validation]
    D --> H
    E --> H
    H --> I[test_kool_bundle.py]

    subgraph "Data Layer"
        A
        B
        C
    end

    subgraph "Computations"
        D
        E
        F
    end

    subgraph "Interop & Testing"
        G
        H
        I
    end
```

## Sequence Diagrams

### Chern Character Computation

```mermaid
sequenceDiagram
    participant U as User
    participant KB as KoolBundle
    participant KF as KoolFiltration
    participant LA as Linear Algebra (numpy)

    U->>KB: chern_character()
    KB->>KF: get A_i, Delta_i(j) for each ray
    KB->>KB: compute degree-1 term (c1 contribution)
    KB->>KB: compute degree-2 term (squares of divisors)
    KB->>KB: compute pi correction term
    Note over KB: For each cone σ_i
    KB->>KF: get bifiltration χ_σi(λ1, λ2)
    KB->>LA: intersect_subspaces for each (λ1,λ2)
    KB->>KB: count #π_i(j) from dimension matrix
    KB-->>U: ChernCharacter(rank, c1_coeffs, ch2_value)
```

### Cross-Validation Flow

```mermaid
sequenceDiagram
    participant T as Test
    participant KB as KoolBundle
    participant KlyB as KlyachkoBundle
    participant Conv as Converter

    T->>Conv: klyachko_to_kool(klyachko_bundle)
    Conv-->>T: kool_bundle
    T->>KB: kool_bundle.chern_classes()
    KB-->>T: (c1_kool, c2_kool)
    T->>KlyB: compute_chern_class(klyachko_bundle)
    KlyB-->>T: chow_element
    T->>T: assert c1_kool == c1_klyachko
    T->>T: assert c2_kool == c2_klyachko
```


## Components and Interfaces

### Component 1: KoolFiltration

**Purpose**: Represents a single increasing filtration E_ρ for one ray ρ, parameterized by (A_i, Δ_i(1), ..., Δ_i(r-1), subspaces p_i(1) ⊆ p_i(2) ⊆ ... ⊆ C^r).

```python
class KoolFiltration:
    """Increasing filtration E_ρ(λ) for a single ray ρ (Kool's convention).
    
    E_ρ(λ) = 0                            if λ < A
    E_ρ(λ) = p(1) ∈ Gr(1,r)              if A ≤ λ < A + Δ(1)
    E_ρ(λ) = p(2) ∈ Gr(2,r)              if A + Δ(1) ≤ λ < A + Δ(1) + Δ(2)
    ...
    E_ρ(λ) = C^r (full space)            if λ ≥ A + Δ(1) + ... + Δ(r-1)
    """
    
    def __init__(self, rank: int, A: int, deltas: list[int], 
                 subspaces: list[np.ndarray]):
        """
        Parameters
        ----------
        rank : int
            Ambient dimension r.
        A : int  
            Starting index (filtration is 0 for λ < A).
        deltas : list[int]
            Gap widths [Δ(1), Δ(2), ..., Δ(r-1)], each ≥ 1.
        subspaces : list[np.ndarray]
            Nested subspaces [p(1), p(2), ..., p(r-1)] where
            p(j) has shape (j, rank) and p(j) ⊆ p(j+1).
        """
        ...

    def filtration_at(self, lam: int) -> np.ndarray:
        """Return basis for E_ρ(λ)."""
        ...

    def jump_indices(self) -> list[int]:
        """Return the λ values where the filtration jumps dimension."""
        ...

    @property
    def top_index(self) -> int:
        """Return A + Δ(1) + ... + Δ(r-1), the index where filtration becomes full."""
        ...
```

**Responsibilities**:
- Store and validate the filtration data (A, Δ's, subspaces)
- Validate inclusion chain: p(1) ⊆ p(2) ⊆ ... ⊆ C^r
- Provide E_ρ(λ) for any integer λ
- Report jump indices for algorithmic iteration

### Component 2: KoolBundle

**Purpose**: A toric vector bundle on a toric surface, specified by one KoolFiltration per ray.

```python
class KoolBundle:
    """Toric vector bundle E of rank r using Kool's increasing filtrations.
    
    Determined by a Fan and one KoolFiltration per ray.
    """
    
    def __init__(self, fan: Fan, rank: int, 
                 filtrations: dict[int, KoolFiltration]):
        """
        Parameters
        ----------
        fan : Fan
            The toric surface fan (reuses Fan from toric_stability).
        rank : int
            Bundle rank.
        filtrations : dict[int, KoolFiltration]
            One filtration per ray index.
        """
        ...

    def bifiltration_dim(self, cone_index: int, lam1: int, lam2: int) -> int:
        """Compute χ_σ(λ1, λ2) = dim(E_ρ1(λ1) ∩ E_ρ2(λ2))."""
        ...

    def chern_character(self) -> tuple:
        """Compute ch(E) = (r, ch1, ch2) via Kool's formula."""
        ...

    def chern_classes(self) -> tuple:
        """Compute (c1, c2) from ch(E). c1 = ch1, c2 = (c1²-2·ch2)/2... wait
        Actually c1 = ch1, c2 = (1/2)c1² - ch2."""
        ...

    def double_dual(self) -> 'KoolBundle':
        """Compute E^{∨∨} by taking intersections of limit filtrations.
        For torsion-free sheaves: E^{∨∨}_ρ(λ) = ∩_{σ∋ρ} E_σ(λ, ∞)."""
        ...

    def is_vector_bundle(self) -> bool:
        """Check compatibility: E_{σ}(λ1,λ2) = E_ρ1(λ1) ∩ E_ρ2(λ2) for all cones."""
        ...
```

**Responsibilities**:
- Store bundle data and validate completeness
- Compute bifiltrations (intersection dimensions)
- Compute Chern character and Chern classes
- Compute double dual
- Check vector bundle condition


### Component 3: Conversion Functions

**Purpose**: Convert between Kool and Klyachko representations for cross-validation.

```python
def klyachko_to_kool(bundle: KlyachkoBundle) -> KoolBundle:
    """Convert a KlyachkoBundle to KoolBundle.
    
    Conversion: E_ρ(j) [Kool] = E^ρ(-j) [Klyachko].
    Equivalently: A_i = -(max index where E^ρ is full) and the
    Δ's come from negating the jump indices.
    """
    ...

def kool_to_klyachko(bundle: KoolBundle) -> KlyachkoBundle:
    """Convert a KoolBundle to KlyachkoBundle.
    
    Conversion: E^ρ(i) [Klyachko] = E_ρ(-i) [Kool].
    """
    ...
```

**Responsibilities**:
- Lossless conversion between the two conventions
- Enable cross-validation of Chern class computations

## Data Models

### KoolFiltration Internal Representation

```python
@dataclass
class KoolFiltrationData:
    rank: int          # Ambient dimension r
    A: int             # Start index
    deltas: list[int]  # [Δ(1), ..., Δ(r-1)], each ≥ 1
    subspaces: list[np.ndarray]  # [p(1), ..., p(r-1)]
    # p(j).shape == (j, rank), rows form basis for j-dim subspace
```

**Validation Rules**:
- `len(deltas) == rank - 1`
- `all(d >= 1 for d in deltas)`
- `len(subspaces) == rank - 1`
- `subspaces[j].shape == (j+1, rank)` for j in range(rank-1)
- Inclusion: `span(subspaces[j]) ⊆ span(subspaces[j+1])` for all j

### ChernCharacterResult

```python
@dataclass
class ChernCharacterResult:
    rank: int                 # ch0 = r
    ch1_coeffs: list[Fraction]  # Coefficients in Pic basis (degree-1)
    ch2: Fraction             # Degree-2 term (intersection number)
    
    @property
    def c1_coeffs(self) -> list[Fraction]:
        """c1 = ch1."""
        return self.ch1_coeffs
    
    @property
    def c2(self) -> Fraction:
        """c2 = (1/2)c1² - ch2."""
        ...
```

## Algorithmic Pseudocode

### Algorithm 1: Chern Character (Kool's Formula)

```python
def compute_chern_character(bundle: KoolBundle) -> ChernCharacterResult:
    """
    ch(E) = r 
           - Σ_i (r·A_i + Σ_{j=1}^{r-1} (r-j)·Δ_i(j)) · D_i
           + (1/2)(Σ_i A_i · D_i)²
           + (1/2) Σ_{j=1}^{r-1} (Σ_i (A_i + Σ_{k=1}^j Δ_i(k)) · D_i)²
           - Σ_i Σ_j #π_i(j) · pt
    """
    fan = bundle.fan
    r = bundle.rank
    
    # --- Degree 1: ch1 ---
    # ch1 = -Σ_i (r·A_i + Σ_{j=1}^{r-1} (r-j)·Δ_i(j)) · D_i
    ch1_divisor_coeffs = [Fraction(0)] * len(fan.pic_basis)
    for ray_idx in range(fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        weight = r * filt.A
        for j in range(r - 1):
            weight += (r - (j + 1)) * filt.deltas[j]
        # Subtract weight · D_{ray_idx} expressed in pic_basis
        for coeff, basis_idx in fan.ray_classes[ray_idx]:
            ch1_divisor_coeffs[basis_idx] -= Fraction(weight) * coeff
    
    # --- Degree 2: ch2 ---
    # Term 1: (1/2)(Σ_i A_i · D_i)²
    A_divisor = [Fraction(0)] * len(fan.pic_basis)
    for ray_idx in range(fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        for coeff, basis_idx in fan.ray_classes[ray_idx]:
            A_divisor[basis_idx] += Fraction(filt.A) * coeff
    term1 = Fraction(1, 2) * fan.intersect(A_divisor, A_divisor)
    
    # Term 2: (1/2) Σ_{j=1}^{r-1} (Σ_i (A_i + Σ_{k=1}^j Δ_i(k)) · D_i)²
    term2 = Fraction(0)
    for j in range(1, r):
        divisor_j = [Fraction(0)] * len(fan.pic_basis)
        for ray_idx in range(fan.num_rays()):
            filt = bundle.filtrations[ray_idx]
            index_j = filt.A + sum(filt.deltas[:j])
            for coeff, basis_idx in fan.ray_classes[ray_idx]:
                divisor_j[basis_idx] += Fraction(index_j) * coeff
        term2 += Fraction(1, 2) * fan.intersect(divisor_j, divisor_j)
    
    # Term 3: -Σ_i Σ_j #π_i(j) · pt  (correction from bifiltration)
    pi_correction = Fraction(0)
    for cone_idx in range(fan.num_cones()):
        pi_correction += compute_pi_correction(bundle, cone_idx)
    
    ch2 = term1 + term2 - pi_correction
    
    return ChernCharacterResult(rank=r, ch1_coeffs=ch1_divisor_coeffs, ch2=ch2)
```

**Preconditions:**
- `bundle` is a valid KoolBundle (all filtrations validated)
- Fan has proper intersection pairing defined

**Postconditions:**
- For TP²: ch = (2, 3H, 3/2) → c1=3H, c2=3
- ch0 = rank
- Agrees with existing compute_chern_class after conversion

**Loop Invariants:**
- Each ray contributes exactly once to the degree-1 term
- Each cone contributes exactly once to the π-correction


### Algorithm 2: π-correction computation

```python
def compute_pi_correction(bundle: KoolBundle, cone_idx: int) -> Fraction:
    """Compute Σ_j #π_i(j) for cone σ_i.
    
    #π_i(j) = number of pairs (λ1, λ2) such that:
      - χ_σi(λ1, λ2) < j
      - ∃ λ'1 ≥ λ1: χ_σi(λ'1, λ2) ≥ j
      - ∃ λ'2 ≥ λ2: χ_σi(λ1, λ'2) ≥ j
    
    Equivalently: the cell (λ1,λ2) is "blocked" at level j — it hasn't
    reached dimension j yet, but both its row-successor and column-successor
    eventually do reach j.
    """
    r = bundle.rank
    fan = bundle.fan
    rho1, rho2 = fan.cones[cone_idx]
    filt1 = bundle.filtrations[rho1]
    filt2 = bundle.filtrations[rho2]
    
    # Determine finite range of relevant λ values
    # filt1 goes from 0 at λ < A1 to full at λ ≥ top1
    # filt2 goes from 0 at λ < A2 to full at λ ≥ top2
    lam1_range = range(filt1.A - 1, filt1.top_index + 1)
    lam2_range = range(filt2.A - 1, filt2.top_index + 1)
    
    # Build dimension matrix χ(λ1, λ2)
    chi = {}
    for l1 in lam1_range:
        for l2 in lam2_range:
            chi[(l1, l2)] = bundle.bifiltration_dim(cone_idx, l1, l2)
    
    # For each j from 1 to r, count blocked cells
    total_pi = 0
    for j in range(1, r + 1):
        for l1 in lam1_range:
            for l2 in lam2_range:
                if chi.get((l1, l2), 0) >= j:
                    continue  # Already at level j
                # Check row: ∃ λ'1 ≥ λ1 with χ(λ'1, λ2) ≥ j
                row_ok = any(
                    chi.get((l1p, l2), 0) >= j
                    for l1p in lam1_range if l1p >= l1
                )
                # Check col: ∃ λ'2 ≥ λ2 with χ(λ1, λ'2) ≥ j
                col_ok = any(
                    chi.get((l1, l2p), 0) >= j
                    for l2p in lam2_range if l2p >= l2
                )
                if row_ok and col_ok:
                    total_pi += 1
    
    return Fraction(total_pi)
```

**Preconditions:**
- `cone_idx` is a valid cone index in the fan
- Both filtrations for the cone's rays are properly defined

**Postconditions:**
- Returns a non-negative integer (as Fraction)
- For line bundles (rank 1): always returns 0
- For vector bundles in "general position": may return 0

**Loop Invariants:**
- χ(λ1, λ2) is non-decreasing in both λ1 and λ2 (increasing filtrations)
- The range covers all non-trivial values (outside range, χ is either 0 or r)

### Algorithm 3: Klyachko ↔ Kool Conversion

```python
def klyachko_to_kool(kly_bundle: KlyachkoBundle) -> KoolBundle:
    """Convert E^ρ(i) [decreasing] → E_ρ(j) [increasing] via j = -i.
    
    For a Klyachko filtration with jumps at indices i_1 > i_2 > ... > i_k
    (decreasing convention: E^ρ(i_1) = full, then drops):
    
    The Kool filtration has:
      - A = -(max key) [the negated last index where filtration is full]
      - Jump indices at j = -i_k, -i_{k-1}, ..., -i_1 (increasing)
      - Subspaces: same linear subspaces, reordered
    """
    fan = kly_bundle.fan
    r = kly_bundle.rank
    kool_filtrations = {}
    
    for ray_idx in range(fan.num_rays()):
        kly_filt = kly_bundle.filtrations[ray_idx]
        
        # Extract jump structure from Klyachko filtration
        # In Klyachko: E^ρ(i) = full for i ≤ min_key
        #              E^ρ(i) = subspace at key for min_key < i ≤ key
        #              E^ρ(i) = 0 for i > max_key
        keys = sorted(kly_filt.levels.keys())
        
        if not keys:
            # Trivial filtration: always full space
            # In Kool: A = 0, no deltas (already full at all λ)
            # Use degenerate representation
            kool_filtrations[ray_idx] = KoolFiltration(
                rank=r, A=0, deltas=[], subspaces=[]
            )
            continue
        
        # Klyachko jumps from full→...→0 at keys[0], ..., keys[-1]
        # Kool: E_ρ(j) = E^ρ(-j)
        # Klyachko E^ρ is full for i ≤ keys[0], so
        # Kool E_ρ is full for j ≥ -keys[0], i.e., top_index = -keys[0]
        # Klyachko E^ρ is 0 for i > keys[-1], so
        # Kool E_ρ is 0 for j < -keys[-1], i.e., A > -keys[-1]-1
        
        # Build subspaces at each Kool jump index
        # Kool jump indices (increasing): -keys[-1], ..., -keys[0]
        kool_jumps = sorted([-k for k in keys])  # increasing
        
        # At Kool index j: E_ρ(j) = E^ρ(-j)
        # Collect the chain of subspaces (increasing dimension)
        subspaces = []
        for j in kool_jumps:
            basis = kly_filt.filtration_at(-j)
            dim = subspace_dim(basis, r)
            if 0 < dim < r:
                subspaces.append(subspace_basis(basis, r))
        
        # Determine A and deltas from jump indices
        # A = first j where E_ρ(j) > 0
        # ... (detailed logic)
        
        kool_filtrations[ray_idx] = build_kool_filtration(r, kly_filt)
    
    return KoolBundle(fan=fan, rank=r, filtrations=kool_filtrations)
```

**Preconditions:**
- Input is a valid KlyachkoBundle with consistent filtrations
- All subspaces are properly nested (decreasing chain)

**Postconditions:**
- `kool_to_klyachko(klyachko_to_kool(b))` is equivalent to `b`
- Filtration values agree: `kool.filtration_at(j) == kly.filtration_at(-j)` for all j
- Chern classes are identical after conversion

### Algorithm 4: Double Dual

```python
def compute_double_dual(bundle: KoolBundle) -> KoolBundle:
    """Compute E^{∨∨} for a torsion-free sheaf E.
    
    For a torsion-free toric sheaf, E^{∨∨} is the unique vector bundle
    such that E^{∨∨}_ρ(λ) = ∩_{σ∋ρ} lim_{μ→∞} E_σ(λ, μ).
    
    In practice: for each ray ρ appearing in cones σ1, σ2, ...,
    E^{∨∨}_ρ(λ) = ∩_{σ∋ρ} E_{ρ_other}(∞) ∩ E_ρ(λ)
    
    Since E_{ρ_other}(∞) = C^r (full space), this simplifies to:
    E^{∨∨}_ρ(λ) = E_ρ(λ)  (for vector bundles, double dual is identity).
    
    For non-locally-free sheaves where E_σ(λ1,λ2) ⊊ E_ρ1(λ1) ∩ E_ρ2(λ2),
    the double dual recovers the vector bundle condition.
    """
    fan = bundle.fan
    r = bundle.rank
    new_filtrations = {}
    
    for ray_idx in range(fan.num_rays()):
        # Find all cones containing this ray
        adj_cones = [
            ci for ci, (r1, r2) in enumerate(fan.cones)
            if ray_idx in (r1, r2)
        ]
        
        # For each λ, compute intersection over adjacent cones
        filt = bundle.filtrations[ray_idx]
        new_subspaces = []
        for j, subspace in enumerate(filt.subspaces):
            # Intersect with limits from adjacent cones
            result = subspace
            for ci in adj_cones:
                r1, r2 = fan.cones[ci]
                other_ray = r2 if ray_idx == r1 else r1
                other_filt = bundle.filtrations[other_ray]
                # E_{other}(∞) = full space, so intersection is just E_ρ(λ)
                # For genuine torsion-free sheaves, this would involve
                # the stored bifiltration data
                pass
            new_subspaces.append(result)
        
        new_filtrations[ray_idx] = KoolFiltration(
            rank=r, A=filt.A, deltas=filt.deltas, subspaces=new_subspaces
        )
    
    return KoolBundle(fan=fan, rank=r, filtrations=new_filtrations)
```

**Preconditions:**
- Input is a torsion-free toric sheaf (subspaces form valid chain)
- Fan is smooth and complete

**Postconditions:**
- Output is always a vector bundle (passes `is_vector_bundle()`)
- If input is already a vector bundle, output equals input
- rank(E^{∨∨}) = rank(E)


## Key Functions with Formal Specifications

### Function: KoolFiltration.__init__

```python
def __init__(self, rank: int, A: int, deltas: list[int], subspaces: list[np.ndarray]):
```

**Preconditions:**
- `rank >= 1`
- `len(deltas) == rank - 1` (for non-degenerate case)
- `all(d >= 1 for d in deltas)`
- `len(subspaces) == len(deltas)`
- `subspaces[j].shape == (j+1, rank)` for each j
- Inclusion: `row_space(subspaces[j]) ⊆ row_space(subspaces[j+1])` for all j

**Postconditions:**
- `self.filtration_at(A - 1)` returns empty (0-dim subspace)
- `self.filtration_at(A)` returns `subspaces[0]` (1-dim)
- `self.filtration_at(top_index)` returns `np.eye(rank)` (full space)
- Filtration is non-decreasing: `dim(filtration_at(a)) <= dim(filtration_at(b))` for a <= b

### Function: KoolBundle.bifiltration_dim

```python
def bifiltration_dim(self, cone_index: int, lam1: int, lam2: int) -> int:
```

**Preconditions:**
- `cone_index` is valid (0 ≤ cone_index < fan.num_cones())
- `lam1`, `lam2` are arbitrary integers

**Postconditions:**
- Returns `dim(E_ρ1(lam1) ∩ E_ρ2(lam2))`
- Result is in `[0, rank]`
- Non-decreasing in both arguments: `bifiltration_dim(c, a, b) <= bifiltration_dim(c, a', b')` for a≤a', b≤b'
- `bifiltration_dim(c, -∞, -∞) == 0`
- `bifiltration_dim(c, +∞, +∞) == rank`

### Function: KoolBundle.chern_character

```python
def chern_character(self) -> ChernCharacterResult:
```

**Preconditions:**
- Bundle is valid (all filtrations validated, one per ray)
- Fan has intersection pairing defined

**Postconditions:**
- `result.rank == self.rank`
- For TP² (tangent bundle of P²): c1=3, c2=3
- For O(a) ⊕ O(b) on P²: c1=(a+b)H, c2=a·b
- Agrees with `compute_chern_class` after conversion via `kool_to_klyachko`

### Function: klyachko_to_kool

```python
def klyachko_to_kool(bundle: KlyachkoBundle) -> KoolBundle:
```

**Preconditions:**
- Input is a valid KlyachkoBundle

**Postconditions:**
- For all rays ρ and integers j: `result.filtrations[ρ].filtration_at(j)` spans the same subspace as `bundle.filtrations[ρ].filtration_at(-j)`
- `result.rank == bundle.rank`
- Roundtrip: `kool_to_klyachko(klyachko_to_kool(b))` gives filtrations spanning the same subspaces as `b`

## Example Usage

```python
import numpy as np
from kool_bundle import KoolBundle, KoolFiltration, klyachko_to_kool
from toric_stability import fan_P2, bundle_tangent_P2, compute_chern_class

# --- Example 1: Tangent bundle of P² in Kool notation ---
fan = fan_P2()
r = 2

# TP² in Klyachko: E^ρ0(0)=C², E^ρ0(1)=<e2>, E^ρ0(2)=0
# In Kool (j=-i): E_ρ0(-2)=0, E_ρ0(-1)=<e2>, E_ρ0(0)=C²
# So A0=-1, Δ0(1)=1, p0(1)=<e2>  ... wait
# Actually: E_ρ(j) = E^ρ(-j)
# E_ρ0(j): 0 for j<-1, <e2> for j=-1, C² for j>=0
# NO: E_ρ0(0) = E^ρ0(0) = C² ✓
# E_ρ0(-1) = E^ρ0(1) = <e2> ✓  
# E_ρ0(-2) = E^ρ0(2) = 0 ✓
# So: A=-1, top_index=0, Δ(1)=1, p(1)=<e2>

filt0 = KoolFiltration(rank=2, A=-1, deltas=[1], 
                        subspaces=[np.array([[0.0, 1.0]])])
filt1 = KoolFiltration(rank=2, A=-1, deltas=[1],
                        subspaces=[np.array([[1.0, 0.0]])])
filt2 = KoolFiltration(rank=2, A=-1, deltas=[1],
                        subspaces=[np.array([[-1.0, -1.0]])])

tp2_kool = KoolBundle(fan=fan, rank=2, filtrations={0: filt0, 1: filt1, 2: filt2})

ch = tp2_kool.chern_character()
c1, c2 = tp2_kool.chern_classes()
assert c1 == 3  # c1 = 3H for TP²
assert c2 == 3  # c2 = 3 for TP²

# --- Example 2: Cross-validation ---
tp2_kly = bundle_tangent_P2()
tp2_converted = klyachko_to_kool(tp2_kly)

ch_kool = tp2_converted.chern_character()
chow_kly = compute_chern_class(tp2_kly)

# Compare c1 (degree of c1 as multiple of H)
assert ch_kool.c1_coeffs == [Fraction(3)]  # 3H
assert ch_kool.c2 == chow_kly.deg2  # c2 must match

# --- Example 3: E(a,b,c) bundle ---
# E(1,1,1) on P² has c2 = 1+1+1-1-1-1+1 = 1 (from formula)
# Filtraciones:
# Rayo α: A=-1, Δ(1)=a=1, p(1)=<e1>  
# (In Klyachko: C² for i≤-2, <e1> for i=-1..a-2=−1, 0 for i≥a-1=0)
# Wait: from RESUMEN: Rayo α: C² para i≤-2, línea (1,0) para i=-1..a-2, 0 después
# So Klyachko: E^α(i)=C² for i≤-2, <(1,0)> for -1≤i≤a-2, 0 for i≥a-1
# Kool (j=-i): E_α(j)=0 for j<-(a-2)=j<-a+2, <(1,0)> for -a+2≤j≤1, C² for j≥2... 
# Hmm let me recalculate:
# E_α(j) = E^α(-j). E^α is full for i≤-2, so E_α(j)=C² for j≥2.
# E^α(-1)=<(1,0)> for a≥2 (since -1 in [-1, a-2]), so E_α(1)=<(1,0)>
# E^α(0)=<(1,0)> for a≥2 (since 0 in [-1, a-2] iff a≥2)
# For a=1: E^α(-1)=<(1,0)> (since -1 in [-1,-1]), E^α(0)=0
# So E_α(1)=<(1,0)>, E_α(2)=C² → A=1, Δ(1)=1
```


## Correctness Properties

The following properties must hold universally:

1. **Filtration monotonicity**: ∀ bundle, ∀ ray ρ, ∀ λ1 ≤ λ2:
   `dim(E_ρ(λ1)) ≤ dim(E_ρ(λ2))`

2. **Bifiltration monotonicity**: ∀ bundle, ∀ cone σ, ∀ (λ1,λ2) ≤ (λ'1,λ'2):
   `bifiltration_dim(σ, λ1, λ2) ≤ bifiltration_dim(σ, λ'1, λ'2)`

3. **Rank consistency**: ∀ bundle, ∀ cone σ:
   `Σ m_σ(i,j) == rank` where m_σ is the alternating sum of bifiltration dims

4. **Conversion roundtrip**: ∀ valid KlyachkoBundle b:
   `kool_to_klyachko(klyachko_to_kool(b))` gives same filtration values

5. **Chern class agreement**: ∀ valid KlyachkoBundle b:
   `klyachko_to_kool(b).chern_classes() == compute_chern_class(b)` (after extracting c1, c2)

6. **Double dual is vector bundle**: ∀ torsion-free sheaf E:
   `E.double_dual().is_vector_bundle() == True`

7. **Double dual idempotent on VB**: ∀ vector bundle E:
   `E.double_dual()` has same filtration values as E

8. **Line bundle formula**: For O(a) on P² (rank 1):
   `c1 = a·H, c2 = 0`

9. **Direct sum Chern**: For E⊕F:
   `c1(E⊕F) = c1(E) + c1(F)`, `c2(E⊕F) = c2(E) + c2(F) + c1(E)·c1(F)` ... 
   wait, more precisely: ch(E⊕F) = ch(E) + ch(F)

10. **Known test cases**: 
    - TP²: c1=3H, c2=3
    - E(a,b,c) bundles: c2 = f(a,b,c) as per existing computation

## Error Handling

### Scenario 1: Invalid inclusion chain

**Condition**: `subspaces[j]` is not contained in `subspaces[j+1]`
**Response**: Raise `ValueError` with message identifying which pair fails inclusion
**Recovery**: User must fix subspace definitions

### Scenario 2: Incompatible delta lengths

**Condition**: `len(deltas) != rank - 1` or `len(subspaces) != rank - 1`
**Response**: Raise `ValueError` with expected vs actual lengths
**Recovery**: User must provide correct number of deltas/subspaces

### Scenario 3: Numerical instability in intersection

**Condition**: SVD singular values near threshold
**Response**: Use consistent threshold (1e-10) matching existing code
**Recovery**: Results are rounded to nearest integer for dimensions

### Scenario 4: Degenerate filtration (rank 1)

**Condition**: rank=1 bundle has no intermediate subspaces
**Response**: Handle gracefully with empty deltas/subspaces lists
**Recovery**: Chern character reduces to line bundle formula

## Testing Strategy

### Unit Testing

- Test KoolFiltration construction and validation
- Test filtration_at for boundary values
- Test bifiltration_dim computation
- Test Chern character for known bundles (TP², O(a), E(a,b,c))

### Property-Based Testing (Hypothesis)

**Library**: hypothesis

- Roundtrip conversion: klyachko → kool → klyachko preserves filtrations
- Chern class agreement between Kool and Klyachko computations
- Bifiltration monotonicity for random bundles
- Rank consistency (sum of multiplicities = rank) for all cones

### Integration Testing

- Cross-validate against existing `compute_chern_class` for all E(a,b,c) bundles with c2 ≤ 10
- Verify TP² in both conventions gives c1=3H, c2=3
- Verify line bundles O(a) for a in [-5, 5]

## Performance Considerations

- Bifiltration computation is O(r² · range²) per cone — acceptable for r ≤ 10
- π-correction has a triple loop — for rank 2 on surfaces with 3 cones, this is negligible
- numpy vectorization used for intersection computations (SVD-based)
- No need for caching in typical use cases (rank 2-3, 3-4 cones)

## Security Considerations

Not applicable (pure mathematical computation, no I/O, no network).

## Dependencies

- `numpy`: Linear algebra (SVD, matrix operations)
- `fractions.Fraction`: Exact arithmetic for Chern classes
- `toric_stability.Fan`: Reuse existing fan infrastructure
- `toric_stability.{subspace_basis, subspace_dim, intersect_subspaces}`: Linear algebra utilities
- `hypothesis` (dev): Property-based testing
- `pytest` (dev): Test runner
