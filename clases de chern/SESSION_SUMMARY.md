# Session Summary — Kool Notation Rewrite + Betti Numbers on General Toric Surfaces

## What Was Built

### New Files Created
- `kool_bundle.py` — Kool's increasing filtration convention, Chern character/classes, conversions
- `search_kool_p2.py` — Fast stable bundle search on P² (arithmetic, 0.1s)
- `search_kool_Fa.py` — Fast search on F_a (with h-weighted GIT stability)
- `search_kool_dP7.py` — Search on dP7 with full pattern classification
- `search_gui.py` — Tkinter GUI for search + generating function
- `betti_F0.py` — Betti numbers on F₀ with general Ext¹ formula (sympy cancel)
- `betti_general.py` — **General script for ANY smooth toric surface** (fast arithmetic search + sympy Ext¹)
- `betti_action_test.py` — Verify Betti numbers are action-independent
- `view_bifilt_F0.py` — Colored bifiltration viewer

### Modified Files
- `toric_app.py` — Added convention selector (Klyachko/Kool) + dual display
- `calculo_numeros_de_betti/RESUMEN_CONVERSACION.md` — Updated with resolved bugs + Kool↔Klyachko conversion

## Key Mathematical Results

### Betti numbers of moduli M(c₂) on Fano toric surfaces (rank 2, minimal c₂)

| Surface | Rays | c₁ | c₁·H | c₁² | dim | P_t(M) | χ |
|---------|------|----|-------|------|-----|---------|---|
| P² | 3 | H | 3 | 1 | 0 | 1 | 1 |
| P¹×P¹ | 4 | E | 1 | 0 | 1 | 1+t² | 2 |
| F₁ (dP₈) | 4 | D₃ | 2 | 0 | 1 | 1+t² | 2 |
| dP₇ | 5 | D₃ | 1 | -1 | 2 | 1+2t²+t⁴ | 4 |
| dP₆ | 6 | D₃ | 1 | -1 | 2 | 1+3t²+t⁴ | 5 |

### P¹×P¹ with c₂=2:
P_t = 1 + 3t² + 7t⁴ + 7t⁶ + 3t⁸ + t¹⁰ (dim=5, χ=22, palindromic ✓)

### Stable bundle counts on P² (c₁=-H):
c₂=1:1, c₂=2:3, c₂=3:3, c₂=4:6, c₂=5:3, ... (matches known M(D) data)

## Key Technical Decisions

### Kool's Convention
- E_ρ(λ) increasing filtration, parametrized by (A_i, Δ_i(j), p_i(j))
- Conversion: E_ρ(j) [Kool] = E^ρ(-j) [Klyachko]
- Klyachko levels for rank 2: `{-(A+d): eye, -(A+d)+1: line, -A: line}` for Δ>1

### GIT Stability (rank 2)
- Stable iff for each point P: Σ_{i:p_i=P} (H·D_i)·Δ_i < (1/2)·Σ_i (H·D_i)·Δ_i
- Weighted by h_i = H·D_i (matters on surfaces other than P²)
- Δ_i=0 allowed (ray has no line, doesn't participate)

### Ext¹ Formula (General)
- Uses Proposition 1.3.4 with dual basis ω₁,ω₂ per cone
- **Dual basis**: columns of (ray matrix)⁻¹, NOT rows!
- E(x_σ) = Σ m(i,j) · t^{i·ω₁ + j·ω₂} (Klyachko indices directly)
- Denominator: (1-ω₁⁻¹)(1-ω₂⁻¹)
- Simplification: `sympy.cancel()` on the full expression (works for any surface)

### Chern Class (Arithmetic)
- Kool's formula: ch = r - Σ(rA_i + Σ(r-j)Δ_i(j))D_i + (1/2)(ΣA_iD_i)² + (1/2)Σ(Σ(A_i+Σ_kΔ_i(k))D_i)² - Σπ_i·pt
- π-correction: count "blocked cells" in bifiltration
- Pure integer arithmetic, no SVD

### Singularity Layers
- c₂' = c₂ - d (shift per singularity depth d)
- `enumerate_same_cone_configs` works for any number of cones
- General partition enumeration for distributing d across cones

## Bugs Fixed
1. **Dual basis computation**: was taking rows of inverse, should take columns
2. **Klyachko construction for Δ>1**: needed `{kly_full: eye, kly_drop: line, kly_zero: line}` not just `{kly_full: eye, kly_zero: line}`
3. **P¹ mismatch in line-check**: resolved in earlier session (propagation in 4 directions)
4. **Overcounting with Δ=0**: deduplicate patterns for inactive rays

## What Remains (for next session)
1. **GUI for betti_general.py**: input rays, H, c₁, c₂ → compute and display Betti numbers
2. **dP₅ and lower**: need correct ray configurations
3. **Performance**: sympy Ext¹ is ~0.5s per bundle; for large c₂ with many singular sheaves this adds up
4. **Generating function integration**: divide euler chars by η-product
5. **Documentation**: clean up the new files, add docstrings, integrate with existing README
