# `toric_stability.py` — Klyachko stability of a single toric bundle

> **Start with the [main README](../README.md).** It covers the whole project:
> the moduli spaces $M_H(2,c_1,c_2)$, their chambers, Betti numbers and GKM
> graphs, the launcher (`python launcher_gui.py`), the checks
> (`python selftest_all.py`), and the Macaulay2 package. This page documents
> only the first building block, the stability checker for one bundle given by
> its Klyachko filtrations.

A Python module for checking **Klyachko stability** of toric vector bundles on smooth complete toric surfaces.

## What it does

Given a toric surface (specified by a fan) and a vector bundle (specified by Klyachko filtrations), this project:

- Verifies smoothness of the fan
- Computes Chern classes via the Klyachko product formula
- Checks stability and semistability with respect to an ample divisor
- Finds destabilizing subspaces when they exist
- Serializes/deserializes bundle data to JSON
- Cross-validates results against an independent implementation (`check_destabilizing.py`)

## Quick start

```bash
# Requirements: Python 3.10+, numpy, matplotlib, hypothesis (for tests)
pip install numpy matplotlib hypothesis

# Interactive GUI (Tkinter, ships with Python)
python toric_app.py

# CLI with presets
python toric_gui.py --example tp2
python toric_gui.py --example p1xp1 --bundle "O(1,-3)+O(0,3)" --H 1 1

# View past sessions
python toric_gui.py --history
python toric_gui.py --replay 1

# Run tests
python -m pytest test_toric_stability.py -v

# View dependency graph
python dep_graph.py          # ASCII
python dep_graph.py --plot   # matplotlib
```

## Project structure

| File | Purpose |
|------|---------|
| `toric_stability.py` | Core library: Fan, KlyachkoFiltration, KlyachkoBundle, ChowElement, stability checker, serialization |
| `toric_app.py` | Tkinter GUI: edit inputs live, hit Compute, see fan plot + results |
| `toric_gui.py` | CLI/interactive interface with session history |
| `dep_graph.py` | Dependency graph definition + visualization |
| `check_destabilizing.py` | Independent rank-2 P¹×P¹ stability checker (for cross-validation) |
| `test_toric_stability.py` | Property-based + unit tests (50 tests, 11 correctness properties) |
| `toric_history.json` | Auto-saved session history (created on first use) |

## Interfaces

### Python API

```python
from toric_stability import *
from fractions import Fraction

bundle = bundle_tangent_P2()
H = [Fraction(1)]

print(is_stable(bundle, H))        # True
print(compute_chern_class(bundle))  # c1=3H, c2=3
```

### Tkinter app (`toric_app.py`)

A single window with input fields on the left and live output on the right. Edit any field, hit Compute. Results are cached — changing only H doesn't rebuild the fan or bundle.

### CLI (`toric_gui.py`)

Interactive terminal menu or direct command-line arguments. Sessions auto-save for replay.

---

## Feature status

Each feature has four completeness dimensions:

| Symbol | Meaning |
|--------|---------|
| ✓ | Done |
| ◐ | Partial |
| ✗ | Not done |

### Core computation features

| Feature | Works | Tested | In dep_graph | In README |
|---------|-------|--------|--------------|-----------|
| Fan data structure + smoothness | ✓ | ✓ (Property 1) | ✓ | ✓ |
| Klyachko filtration (decreasing, boundary conventions) | ✓ | ✓ (Property 2) | ✓ | ✓ |
| KlyachkoBundle (validation) | ✓ | ✓ | ✓ | ✓ |
| Linear algebra helpers (intersect, sum, dim) | ✓ | ✓ (Property 3) | ✓ | ✓ |
| Bifiltration computation | ✓ | ✓ (Property 5) | ✓ | ✓ |
| Chern class (Klyachko product formula) | ✓ | ✓ (Properties 4, 5) | ✓ | ✓ |
| Slope computation (μ_H) | ✓ | ✓ | ✓ | ✓ |
| Candidate subspace generation (lattice closure) | ✓ | ✓ (Property 7) | ✓ | ✓ |
| Generic subspace slope | ✓ | ✓ (Property 8) | ✓ | ✓ |
| Stability / semistability check | ✓ | ✓ (Property 6) | ✓ | ✓ |
| Find destabilizing subspace | ✓ | ✓ | ✓ | ✓ |
| Serialization (round-trip) | ✓ | ✓ (Property 11) | ✗ | ✓ |
| Cross-validation with check_destabilizing.py | ✓ | ✓ (Properties 9, 10) | ✗ | ✓ |

### Convenience constructors

| Feature | Works | Tested | In dep_graph | In README |
|---------|-------|--------|--------------|-----------|
| fan_P2(), fan_P1xP1() | ✓ | ✓ | ✗ (presets) | ✓ |
| bundle_tangent_P2() | ✓ | ✓ | ✗ (presets) | ✓ |
| bundle_direct_sum_P1xP1(a1,b1,a2,b2) | ✓ | ✓ | ✗ (presets) | ✓ |
| bundle_from_check_destabilizing_params() | ✓ | ✓ | ✗ | ✓ |

### UI features

| Feature | Works | Tested | In dep_graph | In README |
|---------|-------|--------|--------------|-----------|
| Tkinter app (live edit + compute) | ✓ | ✗ | ✓ (uses cache) | ✓ |
| CLI interactive menu | ✓ | ✗ | ✗ | ✓ |
| CLI --example mode | ✓ | ✗ | ✗ | ✓ |
| Custom fan input (GUI + CLI) | ✓ | ✗ | ✗ | ✓ |
| "Complete" cones shortcut | ✓ | ✗ | ✗ | ✓ |
| Input validation (retry on error) | ✓ | ✗ | ✗ | ✓ |
| Session history (auto-save + replay) | ✓ | ✗ | ✗ | ✓ |
| Fan plot with labeled rays | ✓ | ✗ | ✗ | ✓ |
| Computation cache (4-stage) | ✓ | ✗ | ✓ | ✓ |

### Infrastructure

| Feature | Works | Tested | In dep_graph | In README |
|---------|-------|--------|--------------|-----------|
| Dependency graph (DAG definition) | ✓ | ✗ | ✓ (self) | ✓ |
| Dependency graph ASCII visualization | ✓ | ✗ | ✗ | ✓ |
| Dependency graph matplotlib plot | ◐ | ✗ | ✗ | ✓ |
| Property-based test suite (11 properties) | ✓ | ✓ | ✗ | ✓ |

---

## How to document new features

When you add a new feature, update these things:

1. **This README** — add a row to the appropriate feature table above
2. **dep_graph.py** — if the feature is a new computation node, add a `Node(...)` to `DEPENDENCY_GRAPH`
3. **test_toric_stability.py** — add at least one property-based test or unit test
4. **The feature table** — mark each column (Works/Tested/In dep_graph/In README)

### Template for a new computation node

```python
# In dep_graph.py, append to DEPENDENCY_GRAPH:
Node(
    name="my_new_thing",
    input_fields=["my_field"],      # [] if purely computed from upstream
    depends_on=["bundle", "H"],     # what it needs
    description="Compute the Bogomolov discriminant",
),
```

### Template for a new property test

```python
# In test_toric_stability.py:
# Feature: toric-stability, Property N: <short name>
@given(bundle=bundle_direct_sum_P1xP1_strategy())
@settings(max_examples=100)
def test_my_property(bundle):
    """Property N: <statement>.
    **Validates: Requirements X.Y**
    """
    # ... assert something ...
```

## Mathematical background

The module implements Klyachko's criterion for stability of equivariant vector bundles on smooth complete toric varieties (restricted to surfaces). Key references:

- Klyachko, "Equivariant bundles on toral varieties" (1989)
- Kool, "Moduli spaces of sheaves on toric varieties" (2010)
- Perling, "Graded rings and equivariant sheaves on toric varieties" (2004)
