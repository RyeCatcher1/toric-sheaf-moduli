# Implementation Plan: toric-stability

## Overview

Build `toric_stability.py` incrementally from foundational data structures through to the stability checker, with `test_toric_stability.py` containing property-based tests (hypothesis) and unit tests. Each task produces testable output and builds on previous steps.

## Tasks

- [x] 1. Linear algebra helpers and Fan data structure
  - [x] 1.1 Implement linear algebra helpers
    - Create `toric_stability.py` with `subspace_basis`, `intersect_subspaces`, `sum_subspaces`, `subspace_dim` functions
    - Use SVD with threshold 1e-10 for rank detection
    - All subspaces represented as row-basis numpy arrays
    - _Requirements: 2.5_

  - [x] 1.2 Write property test for subspace dimension formula
    - **Property 3: Subspace dimension formula**
    - For any two subspaces A, B of R^n: dim(A∩B) + dim(A+B) == dim(A) + dim(B)
    - Use hypothesis strategy generating random row-basis matrices
    - **Validates: Requirements 2.5**

  - [x] 1.3 Implement Fan class
    - Define `Fan` class with `rays`, `cones`, `pic_basis`, `ray_classes`, `intersect` attributes
    - Implement `is_smooth()` checking |det(ray_i, ray_j)| == 1 for all cones
    - Implement `num_rays()` and `num_cones()` helpers
    - _Requirements: 1.1, 1.2, 1.5, 1.6_

  - [x] 1.4 Write property test for smoothness check
    - **Property 1: Smoothness check equals determinant condition**
    - For any fan, `is_smooth()` returns True iff |det| == 1 for every cone
    - **Validates: Requirements 1.2**

- [x] 2. Klyachko filtration and bundle data structures
  - [x] 2.1 Implement KlyachkoFiltration class
    - `filtration_at(i)` returning basis matrix following decreasing convention
    - `support()` returning range of jump indices
    - `graded_dim(i)` returning dim E^ρ(i) - dim E^ρ(i+1)
    - Convention: E^ρ(i) = V for i ≤ min(keys), E^ρ(i) = 0 for i > max(keys)
    - _Requirements: 2.1, 2.2, 2.3, 2.4_

  - [x] 2.2 Write property test for filtration monotonicity
    - **Property 2: Filtration monotonicity and boundary convention**
    - For any valid filtration and i ≤ j: dim(filtration_at(i)) ≥ dim(filtration_at(j))
    - Boundary: filtration_at(min-1) has full rank, filtration_at(max+1) has dim 0
    - **Validates: Requirements 2.2, 2.4**

  - [x] 2.3 Implement KlyachkoBundle class
    - Combine `Fan` + `rank` + `dict[int, KlyachkoFiltration]`
    - Validate rank consistency and completeness (one filtration per ray)
    - Raise `ValueError` on mismatches
    - _Requirements: 2.3_

- [x] 3. Convenience constructors
  - [x] 3.1 Implement fan constructors
    - `fan_P2()`: rays (1,0), (0,1), (-1,-1); Pic = Z·H; intersection H²=1
    - `fan_P1xP1()`: rays (±1,0), (0,±1); Pic = Z·H₁⊕Z·H₂; H₁²=H₂²=0, H₁·H₂=1
    - _Requirements: 1.3, 1.4_

  - [x] 3.2 Implement bundle constructors
    - `bundle_tangent_P2()`: TP² with standard Klyachko filtrations
    - `bundle_direct_sum_P1xP1(a1, b1, a2, b2)`: O(a1,b1)⊕O(a2,b2)
    - _Requirements: 3.4, 3.5, 5.5, 5.6_

- [x] 4. Checkpoint
  - Ensure all tests pass, ask the user if questions arise.

- [x] 5. Chow ring and Chern class computation
  - [x] 5.1 Implement ChowElement class
    - Truncated Chow ring element: deg0 (Fraction), deg1 (list[Fraction]), deg2 (Fraction)
    - `multiply(other)` using intersection pairing for deg1×deg1 → deg2
    - `power(m)` using exact expansion (1+α)^m = 1 + m·α + m(m-1)/2·α²
    - _Requirements: 3.2, 3.3_

  - [x] 5.2 Implement bifiltration computation
    - `compute_bifiltration(bundle, cone_index)` returning dict[(i,j)] -> m_σ(i,j)
    - `check_compatibility(bundle)` verifying Σ m_σ(i,j) = rank for all cones
    - Raise `ValueError` on compatibility failure
    - _Requirements: 4.1, 4.2, 4.3_

  - [x] 5.3 Write property test for bifiltration multiplicity sum
    - **Property 5: Bifiltration multiplicity sum equals rank**
    - For any valid bundle and any cone σ: Σ_{i,j} m_σ(i,j) == rank
    - **Validates: Requirements 4.1, 4.2**

  - [x] 5.4 Implement compute_chern_class
    - Product formula: c(E) = ∏_σ ∏_{(i,j)} (1+i·D_ρ₁+j·D_ρ₂)^{m_σ(i,j)} · ∏_ρ ∏_i (1+i·D_ρ)^{-gr(i)}
    - Return ChowElement with c₀=1, c₁, c₂
    - _Requirements: 3.1_

  - [x] 5.5 Write property test for line bundle Chern class
    - **Property 4: Line bundle Chern class**
    - For any line bundle O(D) on a smooth toric surface, c₁ recovers the divisor class D
    - **Validates: Requirements 3.1**

- [x] 6. Stability checker
  - [x] 6.1 Implement slope computation
    - `compute_h_weights(bundle, H)` computing h_ρ = H · D_ρ for each ray
    - `compute_mu(bundle, H, W)` computing slope μ_H(W)
    - `compute_mu_total(bundle, H)` computing slope μ_H(E) of the full bundle
    - Raise `ValueError` if H is not ample (some h_ρ ≤ 0)
    - _Requirements: 5.1_

  - [x] 6.2 Implement candidate subspace generation
    - `generate_candidate_subspaces(bundle)` closing filtration steps under ∩ and +
    - Iterate until no new subspaces generated
    - Filter to proper nonzero subspaces (0 < dim < rank)
    - _Requirements: 5.3_

  - [x] 6.3 Write property test for candidate subspace lattice closure
    - **Property 7: Candidate subspace set is closed under lattice operations**
    - For any two candidates A, B: if A∩B nonzero it's in the set; if A+B proper it's in the set
    - **Validates: Requirements 5.3**

  - [x] 6.4 Implement generic subspace slope
    - `generic_subspace_slope(bundle, H, d)` using formula: max(0, d + dim E^ρ(i) − r)
    - _Requirements: 5.4_

  - [x] 6.5 Write property test for generic subspace slope formula
    - **Property 8: Generic subspace slope formula**
    - Verify formula (1/d)·Σ_ρ h_ρ·Σ_i max(0, d+dim E^ρ(i)−r) for constructed bundles
    - **Validates: Requirements 5.4**

  - [x] 6.6 Implement stability/semistability checks
    - `is_stable(bundle, H)` checking μ_H(W) < μ_H(E) for all proper nonzero W
    - `is_semistable(bundle, H)` checking μ_H(W) ≤ μ_H(E)
    - `find_destabilizing_subspace(bundle, H)` returning W with μ_H(W) > μ_H(E) or None
    - Test both candidate subspaces and generic subspaces of each dimension
    - _Requirements: 5.1, 5.2, 5.4, 5.5, 5.6_

  - [x] 6.7 Write property test for equal-slope direct sums
    - **Property 6: Equal-slope direct sums are semistable**
    - For O(D₁)⊕O(D₂) with D₁·H = D₂·H, bundle is semistable w.r.t. H
    - **Validates: Requirements 5.1, 5.2**

- [x] 7. Checkpoint
  - Ensure all tests pass, ask the user if questions arise.

- [x] 8. Serialization
  - [x] 8.1 Implement bundle_to_dict and bundle_from_dict
    - Serialize fan (rays, cones, pic_basis, ray_classes, intersect_matrix), rank, filtrations
    - Deserialize back to KlyachkoBundle with proper numpy arrays and Fraction coefficients
    - Raise `ValueError` on malformed input
    - _Requirements: 7.1, 7.2_

  - [x] 8.2 Write property test for serialization round-trip
    - **Property 11: Serialization round-trip**
    - bundle_to_dict(bundle_from_dict(bundle_to_dict(b))) == bundle_to_dict(b)
    - **Validates: Requirements 7.1, 7.2, 7.3**

- [x] 9. Cross-validation with check_destabilizing.py
  - [x] 9.1 Implement cross-validation tests
    - Build rank-2 bundles on P¹×P¹ matching `check_destabilizing.py` parametrization
    - Convert jump indices + subspace configs to KlyachkoBundle objects
    - Compare stability results: no destabilizing subbundle → semistable; destabilizing → not stable
    - Report specific bundle data on contradictions
    - _Requirements: 6.1, 6.2, 6.3_

  - [x] 9.2 Write property test for cross-validation (no destabilizing implies semistable)
    - **Property 9: Cross-validation — no destabilizing subbundle implies semistable**
    - For rank-2 bundles on P¹×P¹ where check_destabilizing finds no destabilizing line subbundle, confirm semistable
    - **Validates: Requirements 6.1**

  - [x] 9.3 Write property test for cross-validation (destabilizing implies not stable)
    - **Property 10: Cross-validation — destabilizing subbundle implies not stable**
    - For rank-2 bundles on P¹×P¹ where check_destabilizing finds a destabilizing line subbundle, confirm not stable
    - **Validates: Requirements 6.2**

- [x] 10. Final checkpoint
  - Ensure all tests pass, ask the user if questions arise.

## Notes

- Tasks marked with `*` are optional and can be skipped for faster MVP
- The module is a single file `toric_stability.py`; tests go in `test_toric_stability.py`
- All property tests use `hypothesis` with `@given` decorator and `max_examples=100`
- Cross-validation tests import from `check_destabilizing.py` directly
- Numerical tolerance: SVD threshold 1e-10 throughout
