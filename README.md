# Moduli of rank-2 sheaves on toric surfaces

Python code and a Macaulay2 package for studying the moduli space

$$M = M_H(2, c_1, c_2)$$

of $H$-stable torsion-free sheaves of rank 2 on a smooth projective toric
surface $X$. When $c_1\cdot H$ is odd there are no strictly semistable
sheaves, so $M$ is smooth and projective, and the torus $T=(\mathbb C^*)^2$ of
$X$ acts on it. The code uses that action. It enumerates the $T$-fixed
sheaves (Klyachko–Kool) and their tangent weights $\mathrm{Ext}^1(E,E)$.
From those it computes, **for every chamber of the ample cone**:

- the Betti numbers of $M$ (Białynicki-Birula decomposition),
- the GKM graph, the numbers $K_M\cdot C$ on the invariant curves, whether
  $M$ is Fano, its Fano index, and the volume $(-K_M)^{\dim M}$ (Atiyah–Bott
  localization).

Author: Mateo Hidalgo. Code accompanying a thesis project.

> **Language.** This README is in English. The launcher, most code comments,
> the research notes and part of the console output are in Spanish.

---

## Contents

1. [At a glance](#at-a-glance)
2. [Quick start](#quick-start)
3. [One example, in Python and in Macaulay2](#one-example-in-python-and-in-macaulay2)
4. [Walking across the chambers](#walking-across-the-chambers)
5. [Running your own case](#running-your-own-case)
6. [The important functions](#the-important-functions)
7. [The launcher](#the-launcher)
8. [How the results are checked](#how-the-results-are-checked)
9. [Other results you can reproduce](#other-results-you-can-reproduce)
10. [Repository layout](#repository-layout)
11. [Limitations](#limitations)
12. [Troubleshooting](#troubleshooting)
13. [References](#references)

---

## At a glance

```mermaid
flowchart LR
    A["Toric surface X<br/>(rays of the fan)"] --> B["Numerical walls<br/>and exact chambers"]
    B --> C["T-fixed sheaves<br/>(Klyachko–Kool)<br/>+ Ext¹ weights"]
    C --> D["Betti numbers<br/>(Białynicki-Birula)"]
    C --> E["GKM graph<br/>K_M·C · Fano · index<br/>(−K_M)ⁿ"]
```

| Stage | What is computed | Python | Macaulay2 |
|---|---|---|---|
| 1. Surface | Picard group, intersection form, $K_X$, smoothness | `numerical_walls_v2.build_surface` | `toricSurface` |
| 2. Walls and chambers | all numerical walls ($\xi\equiv c_1$ mod 2, $-\Delta\le\xi^2\le-1$), found exhaustively with a Hodge-index bound; one integral $H$ per chamber from an exact rational LP | `exact_chambers.exact_chambers` | `exactChambers` |
| 3. Fixed points | $T$-fixed stable sheaves from Klyachko filtrations, with $T_{[E]}M=\mathrm{Ext}^1(E,E)$ as a multiset of characters | `gkm_kx.fixed_points_from_moduli` | not ported (reads the Python output) |
| 4. Betti numbers | $P_t(M)=\sum_F t^{2n_+(F)}P_t(F)$ over connected fixed components; polygon spaces for positive-dimensional $F$ | `betti_bb.assemble` | `bbPoincare`, `assembleBB` |
| 5. GKM and Fano | invariant curves, $K_M\cdot C$, $-K_M$ ample or nef, Fano index, $(-K_M)^n$ | `gkm_kx.analyze` | `buildEdges`, `fanoVerdict`, `fanoIndex`, `minusKTop` |
| 6. Non-isolated fixed loci | degrees of the normal bundles of fixed curves, from $\xi$-independence of the localization sum | `normal_degrees.report` | `solveNormalDegrees` |

All arithmetic in the decisive steps is exact (integers and `Fraction`); no
floating-point test decides a wall, a chamber or a stability condition.

---

## Quick start

**Requirements:** Python ≥ 3.10 with `numpy`, `sympy` and `matplotlib`
(plus `pytest` and `hypothesis` for the tests). Tkinter is needed for the
GUIs. Macaulay2 ≥ 1.22 is optional; see [Troubleshooting](#troubleshooting)
for installing it on Windows, macOS or Linux.

```bash
git clone <repository-url>
cd <repository-folder>
pip install -r requirements.txt
cd "clases de chern"
```

All commands below are run from inside `clases de chern/`.

**1. Check that everything works.** This takes about two minutes the first
time, and less afterwards:

```bash
python selftest_all.py
```

```text
  Klyachko filtrations, Chern classes, stability (50 tests)   PASS   11.4s
  Klyachko's direct Chern formula vs. the product formula     PASS    0.4s
  Numerical walls: fast (Fincke-Pohst) vs. brute force        PASS    4.9s
  Exact chambers (rational simplex)                           PASS    2.6s
  Polygon spaces and Mbar_{0,n}                               PASS    0.1s
  GKM on P^3: forced graph, -K ample, (-K)^3 = 64             PASS    0.1s
  Bialynicki-Birula assembly, worked example (V1-V4)          PASS   13.1s
  lambda(u) determinant bundles (tests A-D)                   PASS    2.3s
  lambda(u) decides an ambiguous GKM graph                    PASS   27.7s
  Normal degrees for positive-dimensional fixed loci          PASS   35.1s
  Rigid walls / Ellingsrud-Goettsche wall-crossing            PASS    6.8s
  Quickstart: M is V_7 (rho 2, index 2, (-K)^3 = 56)          PASS    7.1s
  Macaulay2 package: 5 TESTs + 192 checks against the Python  PASS    8.6s

13/13 checks passed in 120s
```

The last line runs only if `M2` is found, natively or inside WSL on Windows.
Otherwise it is reported as `SKIP`.

**2. Run the guided example** (next section):

```bash
python quickstart.py
```

**3. Open the launcher**, the graphical entry point to every tool:

```bash
python launcher_gui.py
```

---

## One example, in Python and in Macaulay2

The surface is $X=\mathrm{Bl}_2\mathbb P^2$, with fan rays
$(1,0),(0,1),(-1,1),(0,-1),(1,-1)$. We take
$c_1=(1,1,0)$ in the Picard basis $\lbrace D_3,D_4,D_5\rbrace$, $c_2=2$ and
$H=(1,3,1)$.

Both scripts below run all six steps and print the results:

| | Python | Macaulay2 |
|---|---|---|
| script | `python quickstart.py` | `cd m2` then `M2 --script quickstart.m2` |
| interactive | `python`, from inside `clases de chern/` | `M2`, from inside `clases de chern/m2/` |

The rest of this section is the same computation step by step. Every value in
the comments is checked by the test suite.

### Step 1: the surface

```python
from numerical_walls_v2 import build_surface

rays = [(1, 0), (0, 1), (-1, 1), (0, -1), (1, -1)]
X = build_surface(rays)
X.rho                        # 3          Picard rank; basis {D3, D4, D5}
X.Q                          # [[0, 1, 0], [1, 0, 1], [0, 1, -1]]   intersection form
[X.sq(d) for d in X.D]       # [-1, -1, 0, 0, -1]                   D_i^2
mK = [-k for k in X.K]       # [1, 2, 1]  -K_X
X.sq(mK)                     # 7          (-K_X)^2
```

```m2
needsPackage("ToricSheafModuli", FileName => "ToricSheafModuli.m2")

S = toricSurface {{1,0},{0,1},{-1,1},{0,-1},{1,-1}}
S#"rho"                          -- 3
S#"intMatrix"                    -- {{0, 1, 0}, {1, 0, 1}, {0, 1, -1}}
S#"selfInt"                      -- {-1, -1, 0, 0, -1}
mK = minusCanonical S            -- {1, 2, 1}
intersectionForm(S, mK, mK)      -- 7
```

### Step 2: the numbers of the moduli problem

```python
c1, c2, H = [1, 1, 0], 2, [1, 3, 1]
X.sq(c1)                             # 2
X.dot(c1, H)                         # 5   odd: no strictly semistable sheaves
4*c2 - X.sq(c1) - 3                  # 3   = dim M
all(X.dot(H, d) > 0 for d in X.D)    # True   H is ample
```

```m2
c1 = {1,1,0}; c2 = 2; H = {1,3,1};
md = modulusData(S, c1, c2, H);
(md#"c1Sq", md#"c1DotH", md#"c1DotHodd")   -- (2, 5, true)
md#"dimM"                                  -- 3
md#"ample"                                 -- true
```

### Step 3: walls and chambers

There are 5 numerical walls and 6 chambers. Each chamber gets one integral
$H$ with $c_1\cdot H$ odd. Ours is $H=(1,3,1)$.

```python
from exact_chambers import exact_chambers

walls, chambers = exact_chambers(rays, c1, c2)
len(walls)                        # 5
[H for signs, H in chambers]      # [[6, 2, 1], [4, 2, 1], [2, 2, 1], [1, 3, 1], [1, 5, 1], [1, 7, 1]]
```

```m2
ec = exactChambers(S, c1, c2);
ec#"nWalls"                       -- 5
ec#"representatives"              -- {{1, 3, 1}, {1, 5, 1}, {1, 7, 1}, {2, 2, 1}, {4, 2, 1}, {6, 2, 1}}
```

### Step 4: the fixed points and their tangent weights

This step exists only in Python: the Klyachko–Kool enumeration is not
ported. With `mode="bound"` the search runs up to a proven bound for the
filtration jumps $\Delta_i$, so the list is complete
(see [When does the search stop?](#when-does-the-search-stop)).

```python
import gkm_kx

from effective_bound import stop_line

fps, extra = gkm_kx.fixed_points_from_moduli(rays, H, c1, c2, mode="bound")
len(fps)                 # 6
stop_line(extra["stop"], "en")
# '[search] COMPLETE (proven): max_delta = 4 reaches the theoretical bound N = 4'
fps[0].weights           # [(1, 0), (0, -1), (1, 1)]   characters of Ext^1(E, E)
```

In Macaulay2 the six weight lists are entered directly. This is the M2
notation for a $T$-variety with isolated fixed points:

```m2
fps = {
    tFixedPoint("d0.0", {{1,0},{0,-1},{1,1}}),
    tFixedPoint("d0.1", {{0,1},{-1,0},{1,1}}),
    tFixedPoint("d0.2", {{1,0},{0,1},{1,1}}),
    tFixedPoint("d0.3", {{1,0},{0,-1},{-1,-1}}),
    tFixedPoint("d0.4", {{-1,0},{2,1},{-1,-1}}),
    tFixedPoint("d0.5", {{-1,0},{-1,-1},{-2,-1}})
    };
```

### Step 5: Betti numbers

$P_t(M)=1+2t^2+2t^4+t^6$, so $b_2(M)=2$.

```python
import betti_bb

betti_bb.assemble(rays, H, c1, c2, mode="bound", verbose=False)   # [1, 2, 2, 1]   (b0, b2, b4, b6)
```

```m2
xi = generalWeight 2;              -- a "very general" one-parameter subgroup
bbPoincare(fps, xi)                -- HashTable{0 => 1, 2 => 2, 4 => 2, 6 => 1}
```

### Step 6: the GKM graph and the anticanonical class

```python
res = gkm_kx.analyze(fps)          # prints the full report and returns a dict
res["unique"]                      # True     the GKM graph is forced
sorted(int(e["KC"]) for e in res["edges"])   # [-4, -4, -4, -2, -2, -2, -2, -2, -2]
res["minusK"]                      # 'ample'  every K_M.C < 0, so M is Fano
res["km_top"]                      # 56       (-K_M)^3 by Atiyah-Bott
```

```m2
be = buildEdges(fps, xi);
be#"unique"                                   -- true
sort apply(be#"edges", ed -> ed#"KC")         -- {-4, -4, -4, -2, -2, -2, -2, -2, -2}
fanoVerdict be#"edges"                        -- "amplio" (ample)
fanoIndex be#"edges"                          -- 2
first minusKTop(fps, 3, {xi, altGeneralWeight 2})   -- 56
```

**Conclusion.** $M$ is a smooth Fano threefold with $b_2=2$, Fano index 2 and
$(-K_M)^3=56$. Index 2 makes it a del Pezzo threefold of degree
$56/8=7$, so $M\cong V_7=\mathrm{Bl}_{pt}\mathbb P^3$.

---

## Walking across the chambers

`chamber_gkm_report.py` repeats steps 3–6 in **every** chamber and draws the
result:

```bash
python chamber_gkm_report.py --preset "dP7 -> V_7"
```

For the example above it prints (abridged):

| chamber | $H$ | fixed points | $P_t(M)$ | GKM | $M$ |
|---|---|---|---|---|---|
| 1 | (1,7,1) | 0 | 0 | — | empty |
| 2 | (1,5,1) | 4 | $1+t^2+t^4+t^6$ | forced, all $K\cdot C=-4$, index 4, $(-K)^3=64$ | $\mathbb P^3$ |
| 3 | (1,3,1) | 6 | $1+2t^2+2t^4+t^6$ | forced, index 2, $(-K)^3=56$ | $V_7$ |
| 4 | (2,2,1) | 6 | $1+2t^2+2t^4+t^6$ | forced, index 2, $(-K)^3=56$ | $V_7$ |
| 5 | (4,2,1) | 4 | $1+t^2+t^4+t^6$ | forced, index 4, $(-K)^3=64$ | $\mathbb P^3$ |
| 6 | (6,2,1) | 0 | 0 | — | empty |

So crossing the walls takes $M$ from empty, to $\mathbb P^3$, to the blow-up
of $\mathbb P^3$ at a point, and back. The PNG and JSON go to `plots/`:

![chamber report for V_7](clases%20de%20chern/documentos/report_V7.png)

Running it took about 5 s here. Larger cases (more rays, larger $c_2$) can
take minutes.

---

## Running your own case

### Input conventions

- **Rays**: primitive vectors of $\mathbb Z^2$ listed **counter-clockwise**,
  with consecutive pairs forming smooth cones. Start with `(1,0),(0,1)` when
  you can. The core functions re-normalize by $GL_2(\mathbb Z)$ anyway.
- **Classes** ($c_1$, $H$): integer vectors in the Picard basis
  $\lbrace D_3,\dots,D_e\rbrace$, where $e$ is the number of rays. So `1,1,0` means
  $D_3+D_4$. Negative entries are fine, e.g. `--c1 -1,0,1`.
- **$c_1\cdot H$ must be odd.** `exact_chambers` only returns such $H$. If you
  pass an $H$ with $c_1\cdot H$ even, the status line warns that the result
  cannot be trusted.
- $\dim M = 4c_2-c_1^2-3$.
- **`--mode`** decides how far the search for fixed sheaves goes; see the
  next section. The default is the proven bound.
- Fixed-point enumerations are cached in `_loci_cache/`. Delete that folder
  to force recomputation.

### When does the search stop?

The enumeration runs over the jumps $\Delta_i\le$ `max_delta`. Every tool that
prints a result also prints why its search stopped:

| `--mode` | What it does | Status line |
|---|---|---|
| `bound` (default) | searches up to the theoretical bound $N$ | `COMPLETE (proven)`; an empty search proves $M=\varnothing$ |
| `converge` | raises `max_delta` from `--max-delta` (4) until nothing changes and $P_t$ is palindromic; stops at `--md-max` (14) or $N$ | `CONVERGED (heuristic)`, or `NOT CONVERGED` |
| `fixed` | one value, `--max-delta` | `NOT CHECKED` |

Any mode reports `COMPLETE (proven)` if it happens to reach $N$. Passing
`--max-delta` without `--mode` keeps the older behaviour of each tool (`fixed`;
`converge` in `chamber_gkm_report.py` and `chambers_general.py`). The windows
have the same choice in a drop-down.

The bound and its proof are in `documentos/effective_bound.tex`. A clean
asymptotic version, $\Delta_i\le\frac D4\max_j|\det(\rho_i,\rho_j)|+c(X,H)$ with
$D=4c_2-c_1^2$ and optimal slope, is proved in `documentos/clean_bound.tex`. It is
computed in exact integer arithmetic, in under a second up to 7 rays; the cost
grows quickly after that (5 to 10 s with 9 rays, minutes with 10). With more
than 9 rays it is computed only if you ask for `--mode bound`.

Convergence can stop too early. Here it settles on $1+t^2+t^4$, while the
complete answer is $1+2t^2+t^4$:

```bash
python betti_bb.py --rays "(1,0),(0,1),(-1,5),(-1,4),(-1,3),(0,-1)" --H 1,2,4,5 --c1 0,0,1,0 --c2 1 --mode converge
python betti_bb.py --rays "(1,0),(0,1),(-1,5),(-1,4),(-1,3),(0,-1)" --H 1,2,4,5 --c1 0,0,1,0 --c2 1 --mode bound
```

### Command line

```bash
# Everything about (X, c1, c2): all chambers, Betti, GKM, fixed points -> plots/*.png + *.json
python chamber_gkm_report.py --rays "(1,0),(0,1),(-1,1),(0,-1),(1,-1)" --c1 1,1,0 --c2 2
python chamber_gkm_report.py --preset F1                  # named surfaces: see presets.py

# One chamber (fixed H)
python betti_bb.py  --rays "(1,0),(0,1),(-1,1),(0,-1),(1,-1)" --H 1,3,1 --c1 1,1,0 --c2 2
python gkm_kx.py moduli --rays "(1,0),(0,1),(-1,1),(0,-1),(1,-1)" --H 1,3,1 --c1 1,1,0 --c2 2

# Walls and chambers only
python exact_chambers.py     --rays "(1,0),(0,1),(-1,1),(0,-1),(1,-1)" --c1 1,1,0 --c2 2
python numerical_walls_v2.py --rays "(1,0),(0,1),(-1,1),(0,-1),(1,-1)" --c1 1,1,0 --c2 2

# A fixed curve instead of isolated points: degrees of the normal bundle, (-K_M)^3
python normal_degrees.py --rays "(1,0),(2,1),(1,1),(0,1),(-1,-1),(0,-1)" --c1 1,0,0,0 --c2 1 --H 1,3,2,1

# GKM for a linear torus action on P^n (here P^2)
python gkm_kx.py pn --weights "(1,0),(0,1),(0,0)"
```

### Presets (`presets.py`)

| name | rays | note |
|---|---|---|
| `P2` | (1,0),(0,1),(−1,−1) | Picard rank 1: one chamber |
| `F0 = P1xP1` | (1,0),(0,1),(−1,0),(0,−1) | $c_1=(1,1)$, $c_2=2$: $M=\mathbb P^3$ |
| `F1` | (1,0),(0,1),(−1,1),(0,−1) | $\dim M=2$: $M=\mathbb P^2$ |
| `F2` | (1,0),(0,1),(−1,2),(0,−1) | has a (−2)-curve |
| `dP7 = Bl_2 P2` | (1,0),(0,1),(−1,0),(−1,−1),(0,−1) | 5 rays |
| `dP7 -> V_7` | (1,0),(0,1),(−1,1),(0,−1),(1,−1) | the example above |
| `dP6 (hexagono)` | hexagon | $(\mathbb P^1)^3$; ambiguous GKM graph decided by symmetry |
| `dP6 / ambiguo K.C` | hexagon | decided by chamber transfer |
| `Bl_3 P2 / indeterminado` | 6 rays | decided only by $\lambda(u)$; not Fano |
| `dP5` | 7 rays | heavy |

---

## The important functions

### Python

The core is a small set of modules. Most of the ~160 other scripts in the
folder are scans, searches and one-off checks built on top of them.

| Function | Module | What it does |
|---|---|---|
| `build_surface(rays)` | `numerical_walls_v2` | Intersection theory of $X$: `.rho`, `.Q`, `.D` (ray classes), `.K`, `.dot`, `.sq`, `.chi_O`, nef cone |
| `enumerate_walls_fast(surf, r, c1, c2)` | `numerical_walls_v2` | Exhaustive numerical walls (Fincke–Pohst under the Hodge-index bound), checked against `bruteforce_stable` |
| `exact_chambers(rays, c1, c2)` | `exact_chambers` | `(walls, [(signs, H)])`: one integral $H$ per chamber, from an exact phase-I simplex. No grid, so thin chambers are not missed |
| `precompute_all_loci(rays, H, c1, c2, max_delta)` | `moduli_viewer_general` | The Klyachko–Kool enumeration of $T$-fixed stable sheaves, layer by torsion length $d$, with $\mathrm{Ext}^1$ weights |
| `get_loci(...)` | `loci_cache` | The same, pickled to `_loci_cache/` and reused |
| `get_loci_mode(..., mode)` | `loci_cache` | The same with a stopping mode; the result has a `"stop"` entry |
| `ray_bounds(rays, H, c1, c2)` | `effective_bound` | Proven bound for each $\Delta_i$; `stop_line` prints the status |
| `fixed_points_from_moduli(rays, H, c1, c2, max_delta)` | `gkm_kx` | Fixed points of $M$ as `FixedPoint(name, weights)` |
| `fixed_points_from_Pn(weights)` | `gkm_kx` | Fixed points of a linear torus action on $\mathbb P^n$ |
| `analyze(fps)` | `gkm_kx` | Pairwise independence, BB Poincaré polynomial, $\rho$, GKM edges (forced or not), $K_M\cdot C$, ample/nef verdict, $(-K_M)^n$ |
| `assemble(rays, H, c1, c2, max_delta)` | `betti_bb` | Betti numbers summed over **connected components** of $M^T$, not strata (see `documentos/de_estratos_a_componentes.html`) |
| `polygon_poincare(n, weights)` | `polygon_space` | $P_t$ of the polygon space, the weighted GIT quotient of $(\mathbb P^1)^n$ by $PGL_2$ (exact for generic weights) |
| `report(rays, H, c1, c2)` | `normal_degrees` | Positive-dimensional fixed curves: solves for $\deg c_1(N_\chi)$, gives $\deg(-K_M\vert_F)$ and $(-K_M)^n$ |
| `compute_betti(rays, H, c1, c2)` | `betti_general` | Older entry point to the enumeration (used by the Betti GUI); now calls `betti_bb` |
| `is_stable`, `compute_chern_class`, `find_destabilizing_subspace` | `toric_stability` | A single toric bundle from its Klyachko filtrations |

Three scripts settle a GKM graph that the weights alone leave ambiguous:

- `gkm_chamber_transfer.py`: transfer edges from another chamber (proved
  valid, gives an equality constraint).
- `explore_unresolved_case.py --symmetry`: automorphisms of the fan.
- `lambda_bundles.py` / `test_lambda_prune.py`: integrality of
  $\deg\lambda(u)\vert_C$ for the determinant bundles
  $\lambda(u)=\det Rp_*(\mathcal E\otimes u)$.

A single toric bundle, for example $T_{\mathbb P^2}$:

```python
from fractions import Fraction
from toric_stability import bundle_tangent_P2, is_stable, compute_chern_class

T = bundle_tangent_P2()
is_stable(T, [Fraction(1)])     # True
ch = compute_chern_class(T)
ch.deg1, ch.deg2                # ([Fraction(3, 1)], Fraction(3, 1))   c1 = 3H, c2 = 3
```

### Macaulay2: package `ToricSheafModuli` (`clases de chern/m2/`)

```m2
needsPackage("ToricSheafModuli", FileName => "ToricSheafModuli.m2")
```

| Layer | Exported functions |
|---|---|
| 1. Surface | `toricSurface`, `normalizeRays`, `intersectionForm`, `rayClass`, `minusCanonical`, `isAmpleClass`, `dimModuli`, `bogomolovDisc`, `modulusData` |
| 2. Walls and chambers | `numericalWalls`, `exactChambers`, `strictlyFeasible`, `solvePhase1` |
| 3. Polygon spaces, BB | `poincareM0`, `polygonPoincare`, `assembleBB`, `isPalindromic`, `fmtBetti` |
| 4. GKM, localization | `tFixedPoint`, `generalWeight`, `altGeneralWeight`, `pairwiseIndependent`, `bbPoincare`, `buildEdges`, `fanoVerdict`, `fanoIndex`, `ambiguityReport`, `minusKTop` |
| 5. Fixed curves | `normalComponent`, `normalContribution`, `solveNormalDegrees` |
| 6. Interop | `loadFixtures`, `strataFromFixture`, `fixedPointsFromFixture`, `runSelfTest` |

```bash
cd m2
M2 --script quickstart.m2     # the six steps above
M2 --script demo.m2           # a tour of all five layers, including an ambiguous GKM graph
M2 --script run_tests.m2      # 5 TEST blocks + 192 checks against the Python
```

On Windows with Macaulay2 inside WSL, prefix each command with `wsl`, e.g.
`wsl M2 --script quickstart.m2`, from the same `m2` folder. The package's
own README (`m2/README.md`, in Spanish) explains what is ported and what is
not.

---

## The launcher

`python launcher_gui.py` opens every tool from one window. The first tab,
**★ Empezar aquí**, has only the essentials:

1. check the installation (`selftest_all.py`);
2. the guided example in Python and in Macaulay2;
3. the three main tools: the full chamber report, the Betti calculator and
   the GKM / $-K_M$ analyser.

The other tabs group the remaining tools by topic. Each card says whether
the tool is **★ principal**, *auxiliar* or a *versión anterior*.

![launcher](clases%20de%20chern/documentos/launcher.png)

---

## How the results are checked

- `selftest_all.py` runs every self-test in its own process and checks both
  the exit code and the expected output (table above). Among them:
  - fast wall enumeration against brute force;
  - $\mathbb P^3$ as a GKM space ($(-K)^3=64$);
  - $\chi^T(X,\mathcal O_X)=1$ and Riemann–Roch for the $\lambda(u)$
    bundles;
  - the BB assembly on a worked example with a fixed curve, where the naive
    strata sum gives $\chi=14$ and the component sum gives the correct
    $\chi=8$;
  - the Ellingsrud–Göttsche wall-crossing polynomial for random
    polarizations: palindromic, independent of the anchor, and $b_0$
    equal to the signed count of rigid walls.
- `test_toric_stability.py` holds 50 tests, 12 of them property-based
  (Hypothesis), of the Klyachko machinery: filtrations, bifiltrations, Chern classes,
  stability, serialization. It also cross-validates against an independent
  rank-2 implementation in `primera iteracion de busqueda fv toricos estables/check_destabilizing.py`.
- **Python ↔ Macaulay2.** `gen_m2_fixtures.py` writes reference values
  computed by the Python to `m2/m2_fixtures.m2`, and `runSelfTest` in M2
  compares all 192 of them. No expected number in the M2 tests is typed by
  hand. Regenerate the fixtures with `python gen_m2_fixtures.py`.
- `test_effective_bound.py` checks the proven bound against brute-force
  enumeration, and the stopping modes, including a case where convergence
  gives a wrong answer.
- **Independent check of each result.** When some ruling $F$ has $c_1\cdot F$
  odd, the Betti tools and the chamber report also compute $P_t(M)$ by
  Ellingsrud–Göttsche wall-crossing from an empty chamber (`rigid_walls.py`),
  which uses neither fixed points nor $\mathrm{Ext}^1$, and print
  `[contraste] OK` / `[check] OK` or the discrepancy.
- Internal consistency checks are printed by the tools themselves:
  - $P_t$ is palindromic;
  - $\chi_{top}(M)$ equals the number of fixed points;
  - $(-K_M)^n$ is the same for two different general weights;
  - Betti numbers from the weights match those from the enumeration.

---

## Other results you can reproduce

| Result | Where | Command |
|---|---|---|
| $M_H(2,(1,1),2)$ on $\mathbb P^1\times\mathbb P^1$ is $\mathbb P^3$ | — | `python gkm_kx.py moduli --rays "(1,0),(0,1),(-1,0),(0,-1)" --H 1,2 --c1 1,1 --c2 2` |
| An ambiguous GKM graph on $dP_6$: 4 completions, 2 different $K\cdot C$ multisets; the fan's symmetries leave one, and $M$ is Fano | `clases de chern/REPORT_gkm_ambiguity.md` | `python explore_unresolved_case.py --symmetry` |
| A case only $\lambda(u)$ decides: $K\cdot C$ includes 0, so $-K_M$ is nef, not ample | preset `Bl_3 P2 / indeterminado` | `python test_lambda_prune.py` |
| Betti numbers with a positive-dimensional fixed component: why one must sum over components, not strata | `documentos/de_estratos_a_componentes.html` | `python worked_example_bb.py` |
| Fixed curves no longer block $(-K_M)^n$ or the ampleness test | `documentos/fano_puntos_fijos_no_aislados.html` | `python normal_degrees.py --rays "(1,0),(2,1),(1,1),(0,1),(-1,-1),(0,-1)" --c1 1,0,0,0 --c2 1 --H 1,3,2,1 --validate` |
| Connectedness: $b_0(M)$ changes only at "rigid" walls; the non-Walter region starts at 13 rays; no disconnected $M$ found | `clases de chern/REPORT_connectedness.md` | `python test_rigid_walls.py` |

The reports and HTML notes are in Spanish.

---

## Repository layout

```text
.
├── README.md, requirements.txt, .gitignore
├── poincare_m0n.py              Poincaré polynomials of Mbar_{0,n} (used by polygon_space.py)
├── chern class calculations.py  first experiment: formal Chern classes from filtrations
├── talk shariff/twist_check.py  twist-by-O(k) check for a talk
└── clases de chern/             ← the project
    ├── launcher_gui.py          ★ graphical entry point
    ├── quickstart.py            ★ the guided example (Python)
    ├── selftest_all.py          ★ every check, one table
    ├── chamber_gkm_report.py    ★ all chambers of one (X, c1, c2): Betti + GKM + fixed points
    │
    ├── toric_stability.py       Klyachko filtrations, Chern classes, stability   (+ test_toric_stability.py)
    ├── numerical_walls_v2.py    exhaustive numerical walls
    ├── exact_chambers.py        one H per chamber, exact LP
    ├── moduli_viewer_general.py Klyachko–Kool enumeration of fixed sheaves (+ a viewer)
    ├── loci_cache.py            disk cache of the enumeration, stopping modes
    ├── effective_bound.py       proven bound for the enumeration
    ├── betti_bb.py, polygon_space.py, betti_general.py   Betti numbers
    ├── gkm_kx.py                GKM graph, K_M·C, Fano, Atiyah–Bott
    ├── gkm_chamber_transfer.py, explore_unresolved_case.py, lambda_bundles.py   ambiguous graphs
    ├── normal_degrees.py        positive-dimensional fixed components
    ├── rigid_walls.py           wall-crossing, connectedness
    ├── presets.py, codeversion.py
    ├── *_gui.py, toric_app.py   the GUIs opened by the launcher
    │
    ├── m2/                      Macaulay2 package ToricSheafModuli (+ quickstart, demo, tests)
    ├── documentos/              explanatory notes (HTML) and screenshots
    ├── REPORT_*.md              research notes
    ├── plots/                   generated figures and JSON
    ├── calculo_numeros_de_betti/                         first version: P^2 only
    ├── primera iteracion de busqueda fv toricos estables/ first version: stable-bundle search
    └── scan_*, hunt_*, search_*, verify_*, check_*, debug_*, diag_*, …
                                 exploratory scripts with their logs and JSON outputs
```

---

## Limitations

- Rank 2 only, and only polarizations with $c_1\cdot H$ odd.
- "Proven" refers to the enumeration of fixed sheaves. It does not cover the
  later steps (see the next two items). Results in modes `converge` and
  `fixed`, and those of the older exploratory scripts that pass their own
  `max_delta`, are not certified.
- Polygon spaces with $n\ge6$ blocks use Klyachko's formula for the weighted
  GIT quotient (`polygon_betti_klyachko.py`), checked against two other
  methods. The value $P_t(\overline M_{0,n})$ is only a fallback for
  non-generic weights, and the output says so.
- The BB component rule (which strata are the generic points of fixed
  components) is verified by `verify_bb.py` / `verify_bb_all.py` on the
  cases listed there. Regimes beyond them, such as several free Hecke
  lines, are less tested.
- `normal_degrees` handles fixed components of dimension 1 only.
- The Macaulay2 package does not contain the fixed-point enumeration or the
  three disambiguation tools (chamber transfer, symmetry, $\lambda(u)$). It
  detects an ambiguous GKM graph but does not resolve it.
- The many exploratory scripts (`scan_*`, `hunt_*`, `debug_*`, …) record how
  the project developed. The modules listed under
  [The important functions](#the-important-functions) are the maintained
  ones.

---

## Troubleshooting

- **First run is slow.** The enumeration of fixed sheaves is cached in
  `_loci_cache/` (not in the repository), so the second run of a case is
  much faster.
- **`UnicodeEncodeError` on Windows** when redirecting output to a file:
  enable UTF-8 mode first, with `$env:PYTHONUTF8=1` (PowerShell) or
  `set PYTHONUTF8=1` (cmd).
- **`No module named tkinter`** (Linux): `sudo apt-get install python3-tk`.
- **Macaulay2.** Install from <https://macaulay2.com/Downloads/>, or:
  - *Windows:* install WSL with Ubuntu (`wsl --install -d Ubuntu`), then
    inside Ubuntu run `sudo apt-get update && sudo apt-get install macaulay2`.
    `selftest_all.py` and the launcher find it there on their own.
  - *Ubuntu/Debian:* `sudo apt-get install macaulay2`.
  - *macOS:* `brew install Macaulay2/tap/M2`.
- **The precomputed $\mathbb P^2$ tables** `moduli_M27.json` and
  `moduli_M31.json` are not in the repository; the second exceeds GitHub's
  file size limit. The viewer recomputes them when missing, or regenerate
  them with
  `cd calculo_numeros_de_betti && python precompute_moduli.py 27 31`.

---

## References

- A. A. Klyachko, *Equivariant bundles on toral varieties*, Math. USSR-Izv. 35 (1990).
- M. Kool, *Fixed point loci of moduli spaces of sheaves on toric varieties*, Adv. Math. 227 (2011).
- M. Perling, *Graded rings and equivariant sheaves on toric varieties*, Math. Nachr. 263–264 (2004).
- J. Bertin, G. Elencwajg, *Symétries des fibrés vectoriels sur Pⁿ et nombre d'Euler*, Duke Math. J. 49 (1982).
- A. Białynicki-Birula, *Some theorems on actions of algebraic groups*, Ann. of Math. 98 (1973).
- M. F. Atiyah, R. Bott, *The moment map and equivariant cohomology*, Topology 23 (1984).
- M. Goresky, R. Kottwitz, R. MacPherson, *Equivariant cohomology, Koszul duality, and the localization theorem*, Invent. Math. 131 (1998).
- G. Ellingsrud, L. Göttsche, *Variation of moduli spaces and Donaldson invariants under change of polarization*, J. Reine Angew. Math. 467 (1995).
- Z. Qin, *Equivalence classes of polarizations and moduli spaces of sheaves*, J. Differential Geom. 37 (1993).
- C. Walter, *Irreducibility of moduli spaces of vector bundles on birationally ruled surfaces*, in *Algebraic Geometry (Catania, 1993/Barcelona, 1994)*, Lecture Notes in Pure and Appl. Math. 200 (1998).
- J.-C. Hausmann, A. Knutson, *The cohomology ring of polygon spaces*, Ann. Inst. Fourier 48 (1998).
- D. R. Grayson, M. E. Stillman, *Macaulay2, a software system for research in algebraic geometry*, <https://macaulay2.com>.
