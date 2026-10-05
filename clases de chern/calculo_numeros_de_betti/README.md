# Betti Numbers of Moduli of Toric Sheaves on P²

## Overview

We compute Betti numbers of the moduli space M(D) of rank-2 Gieseker-semistable torsion-free sheaves on P² with c₁ = -H and discriminant D = 4c₂ - c₁².

The method uses:
1. The Białynicki-Birula (BB) decomposition with respect to a torus action on M(D).
2. Klyachko's classification of toric sheaves via filtrations.
3. A formula (Ginzburg, cf. paper formula (40)) for Ext¹(E,E) as a T-representation.

## The Moduli Space and Its Fixed Points

The moduli M(D) parametrizes S-equivalence classes of semistable torsion-free sheaves of rank 2, c₁ = -H on P². The torus T = (C*)² acts on P² via (t₁,t₂)·[x:y:z] = [t₁x:t₂y:z], inducing an action on M(D).

The T-fixed points are exactly the **toric sheaves**: sheaves equivariant under the full torus of P². These come in two types:

### 1. Toric Vector Bundles (locally free)
Classified by Klyachko filtrations with three distinct lines in C². For our setup these come from equivariant exact sequences:

```
0 → O(-2D_α - D_β - D_γ) → O((a-2)D_α + (-1)D_β + (-1)D_γ) ⊕ ... → E(a,b,c) → 0
```

where (a,b,c) are positive integers satisfying:
- a + b + c odd (for c₁ = -1)
- f(a,b,c) = ab + ac + bc - (a+b+c)² /4 = c₂ (with the odd correction)
- Stability: 2·max(a,b,c) < a + b + c

### 2. Toric Torsion-Free Sheaves (not locally free)
These are obtained from vector bundles of **lower** discriminant by introducing **singularities**.

## The Map M̄₂(D,d) → M(D - 2rd)

A key structural feature: the toric fixed locus of M(D) decomposes according to a stratification by singularity type.

For rank r = 2 and c₁ = -1 = -H:
- A torsion-free sheaf E fits in 0 → E → E^{∨∨} → Q → 0 where E^{∨∨} is the double dual (a vector bundle) and Q is a skyscraper sheaf of length d.
- The double dual E^{∨∨} has discriminant D - 2rd = D - 4d.
- The parameter d satisfies 0 ≤ d ≤ D/(2r) = D/4.

So the toric fixed points in M(D) decompose as:
```
M(D)^T = ∐_{d=0}^{⌊D/4⌋} { toric sheaves with singularity length d }
```

where:
- **d = 0**: toric vector bundles (locally free sheaves), living in M(D) itself.
- **d = 1**: sheaves whose double dual is a VB in M(D-4), with a single point singularity of colength 1.
- **d = 2**: sheaves whose double dual is a VB in M(D-8), with singularities totaling colength 2.
- etc.

### How singularities are encoded

In the Klyachko data, a singularity at a torus-fixed point x_σ (associated to cone σ = (ρ₁,ρ₂)) corresponds to reducing the E-intersection dimension:

```
E^{ρ₁ρ₂}(i₀, j₀) → E^{ρ₁ρ₂}(i₀, j₀) - 1
```

at a valid position (i₀, j₀). A position is **valid** (preserves torsion-freeness) iff the entry equals 1 and sits at an extreme corner of the nonzero region — specifically where both E(i₀+1, j₀) = 0 and E(i₀, j₀+1) = 0.

For each cone of a rank-2 bundle, there are exactly **2 valid positions** (the two exposed corners of the "staircase" shape).

## Discriminants Computed

| D | c₂ | VBs | d=1 sing. (from M(D-4)) | d=2 sing. (from M(D-8)) | Total |
|---|----|----|------------------------|------------------------|-------|
| 3 | 1 | 1 | — | — | 1 |
| 7 | 2 | 3 | 6 (from 1 VB in M(3)) | — | 9 |
| 11 | 3 | 3 | 18 (from 3 VBs in M(7)) | ? (from M(3)) | 21+ |

## The BB Formula for Betti Numbers

Given a smooth projective variety X with a C*-action (generic 1-PS λ of T), the BB decomposition gives:

```
P_t(X) = Σᵢ t^{2nᵢ} · P_t(Fᵢ)
```

where Fᵢ are the connected components of the fixed locus and nᵢ = dim of the attracting cell at Fᵢ.

Since all our fixed loci are isolated points (the fixed locus tangent dimension n⁰ = 0 in all cases), P_t(Fᵢ) = 1 and:

```
P_t(M(D)) = Σᵢ t^{2nᵢ}
```

The value nᵢ is computed from Ext¹(E,E) as follows:
- Compute Ext¹(E,E) as a T-representation (Laurent polynomial in t₁, t₂).
- Choose a generic λ (we use lexicographic order on t₂ then t₁).
- Count monomials with **positive** weight under λ → that's nᵢ.

## The Ext¹ Formula

For a toric sheaf E on P² (formula (40) from the paper):

```
Ext¹(E,E) = 1 - Σ_σ  E(x_σ)·Ē(x_σ) / ((1 - ω_opp/ω_ρ₁)(1 - ω_opp/ω_ρ₂))
```

where:
- σ = (ρ₁, ρ₂) runs over maximal cones
- ω_ρ = weight of torus action on the homogeneous coordinate of ray ρ
- opp = the ray not in σ
- E(x_σ) = Σ_{i,j} (ω_ρ₁/ω_opp)^i · (ω_ρ₂/ω_opp)^j · m_σ(i,j)
- Ē is the bar involution (χ → χ⁻¹)
- m_σ(i,j) = E^{ρ₁ρ₂}(i,j) + E^{ρ₁ρ₂}(i+1,j+1) - E^{ρ₁ρ₂}(i+1,j) - E^{ρ₁ρ₂}(i,j+1)

This rational expression simplifies (via sympy) to a Laurent polynomial — the character of Ext¹ as a T-representation.

## Singularity Enumeration (Two-Step Validation)

Enumerating valid singularity configurations requires two checks:

### Step 1: Dimension validity (staircase check)
The modified E-intersection table (after reducing cells) must remain:
- Non-negative at all positions
- Weakly decreasing in both i and j directions

This is checked by brute-force over all multisets of d positions from the nonzero region.
For T_{P²}(-2), this gives 14 configs per cone for d=3 — but this overcounts.

### Step 2: Line inclusion validity
When a cell goes from dim 2 to dim 1, a surviving 1-dimensional subspace (line) must be chosen.
The line must satisfy inclusion constraints:
- Must contain whatever line is at (i+1, j) in the modified table
- Must contain whatever line is at (i, j+1) in the modified table

Three cases:
- Both neighbors force the same line → that line (forced)
- Both force different lines → **INVALID** (configuration rejected)
- Neither forces → **FREE** choice, representing a ℙ¹ in the fixed locus

For rank 2 on P² there are at most 3 named lines (L_α, L_β, L_γ from the filtration).
This step reduces 14 → 9 valid configs per cone for d=3.

### Results for T_{P²}(-2):
| d | Same-cone | Points | ℙ¹ |
|---|-----------|--------|-----|
| 1 | 2 | 2 | 0 |
| 2 | 5 | 5 | 0 |
| 3 | 9 | 8 | 1 |

Full enumeration (all partitions across 3 cones):
| d | Total configs | Points | ℙ¹ |
|---|--------------|--------|-----|
| 1 | 6 | 6 | 0 |
| 2 | 27 | 27 | 0 |
| 3 | 95 | 92 | 3 |

## Code Structure

```
calculo numeros de betti/
├── README.md              ← this file
├── betti_helpers.py       ← core computation functions
├── singularity_enum.py    ← singularity enumeration with line-tracking
├── betti_D3_P2.py         ← M(3) and M(7) computations
├── betti_D11_P2.py        ← M(11) computation (partial)
├── betti_D11_d2.py        ← M(11) d=2 layer
├── tables_reference.py    ← reference E-intersection/m tables
├── save_tables.py         ← save all data to JSON
└── tables_data.json       ← persistent storage of results
```

### betti_helpers.py
Core reusable functions:
- `compute_weights_from_action(fan, action_matrix)` — ω_ρ from the torus action
- `find_opposite_ray(fan, cone_index)` — ray not in a given cone
- `compute_E_intersection(bundle, cone_index)` — E^{ρ₁ρ₂}(i,j) table
- `m_from_E_intersection(E_int)` — the m(i,j) alternating sum
- `find_valid_singularities(E_int)` — exposed corners for d=1 singularities
- `introduce_singularity(E_int, point)` — reduce E^{ρ₁ρ₂}(i₀,j₀) by 1
- `compute_E_contribution(bundle, cone, weights)` — E(x_σ) polynomial
- `compute_E_contribution_from_m(m_dict, fan, cone, weights)` — same from modified m
- `compute_ext1(bundle, weights, m_dicts=None)` — full Ext¹ via sympy
- `classify_weights(ext1_expr, t_vars)` — count positive/negative/zero weights
- `poly_bar(poly)` — bar involution on Laurent polynomials
- `format_laurent_poly(poly)` — pretty printing
- `print_bifiltration_matrix(m_dict, ...)` — display m tables
- `print_E_intersection(E_int, ...)` — display intersection tables

### singularity_enum.py
Singularity enumeration with line-tracking:
- `get_line_at_cell(filt1, filt2, i, j)` — which line a dim=1 cell represents
- `is_valid_staircase(E_mod)` — dimension validity check
- `check_line_inclusion(E_int, E_mod, filt1, filt2, positions)` — line inclusion check
- `enumerate_same_cone_configs(bundle, cone_index, d)` — all valid d-block configs on one cone
- `enumerate_all_d_configs(bundle, d)` — all configs across all cones for a given d

### betti_D3_P2.py
Computes M(7) = M(D=7, c₁=-H, c₂=2):
- 3 vector bundles from exact sequences (permutations of widths (2,1,1))
- 6 singular sheaves from M(3) (1 VB × 3 cones × 2 positions)
- Final answer: P_t = 1 + 2t² + 3t⁴ + 2t⁶ + t⁸, χ = 9

### betti_D11_P2.py
Computes M(11) = M(D=11, c₁=-H, c₂=3):
- 3 vector bundles from exact sequences (permutations of widths (3,3,1))
- 18 singular sheaves from M(7) (3 VBs × 3 cones × 2 positions, d=1)
- Missing: d=2 singular sheaves from M(3) (to be added)

### tables_reference.py
Standalone script that prints all E-intersection and m tables for M(3) and M(7) bundles.

## Results

### M(7): P_t = 1 + 2t² + 3t⁴ + 2t⁶ + t⁸
Euler characteristic χ = 9. Palindromic, Poincaré duality satisfied (dim_C = 4).

### M(11): (incomplete, missing d=2)
Current partial: 3 VBs + 18 singular sheaves = 21 fixed points.
Need to add d=2 sheaves from M(3) to complete.
