"""
toric_stability.py — Klyachko stability for toric vector bundles on smooth
complete toric surfaces.

Depends only on numpy and the Python standard library.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Callable, Optional

import numpy as np


# ---------------------------------------------------------------------------
# Linear algebra helpers
# ---------------------------------------------------------------------------

_SVD_THRESHOLD = 1e-10


def subspace_basis(vectors: np.ndarray, n: int) -> np.ndarray:
    """Row-echelon basis for the span of row vectors in R^n.

    Parameters
    ----------
    vectors : np.ndarray
        Matrix whose rows are vectors in R^n. May have 0 rows (empty set).
    n : int
        Ambient dimension.

    Returns
    -------
    np.ndarray
        A matrix whose rows form a basis for the row-space of *vectors*.
        Shape is (rank, n). If the input spans the zero subspace, returns
        an array with shape (0, n).
    """
    if vectors.ndim != 2 or vectors.shape[1] != n:
        if vectors.size == 0:
            return np.empty((0, n), dtype=float)
        raise ValueError(
            f"vectors must be a 2-D array with {n} columns, got shape {vectors.shape}"
        )
    if vectors.shape[0] == 0:
        return np.empty((0, n), dtype=float)

    U, S, Vt = np.linalg.svd(vectors, full_matrices=False)
    rank = int(np.sum(S > _SVD_THRESHOLD))
    if rank == 0:
        return np.empty((0, n), dtype=float)
    return Vt[:rank]


USE_FAST_RANK = True


def _rank_small(A: np.ndarray, n: int) -> int:
    """Rango por MENORES, sin SVD, para n pequeno (1, 2, 3).

    subspace_dim recibe aqui matrices con n = rango del haz = 2 columnas, y
    para eso una SVD es desproporcionada: medido, np.linalg.svd eran 10 384
    llamadas y el 15% del tiempo de get_loci a md=4.  El rango de una matriz
    de 2 columnas es 0 si todo es nulo, 2 si algun menor 2x2 no se anula, y 1
    en otro caso.

    Se usa la MISMA tolerancia absoluta que el camino por SVD para las
    entradas, y una escalada para los menores (un menor es un producto de dos
    entradas, asi que su escala natural es el cuadrado).  Devuelve None si no
    sabe decidir, y entonces el llamante cae al SVD.
    """
    if n > 3:
        return None
    # PYTHON PURO a proposito: las matrices aqui tienen 2 columnas y pocas
    # filas, y el coste no es el algoritmo SVD sino el OVERHEAD de llamar a
    # numpy.  Medido: reemplazar la SVD por menores hechos tambien con numpy
    # salia MAS lento (0.212 s contra 0.192 s por 20 000 llamadas).  Con
    # escalares de Python sobre A.tolist() desaparece ese overhead.
    rows = A.tolist()
    mx = 0.0
    for r in rows:
        for x in r:
            ax = -x if x < 0 else x
            if ax > mx:
                mx = ax
    if mx <= _SVD_THRESHOLD:
        return 0
    if n == 1:
        return 1
    tol2 = _SVD_THRESHOLD * (mx if mx > 1.0 else 1.0)
    if n == 2:
        for i in range(len(rows)):
            ai, bi = rows[i][0], rows[i][1]
            for j in range(i + 1, len(rows)):
                d = ai * rows[j][1] - bi * rows[j][0]
                if (-d if d < 0 else d) > tol2:
                    return 2
        return 1
    return None


def subspace_dim(A: np.ndarray, n: int) -> int:
    """Dimension of the row-space of A in R^n.

    Parameters
    ----------
    A : np.ndarray
        Matrix whose rows span the subspace.
    n : int
        Ambient dimension.

    Returns
    -------
    int
        The rank (number of linearly independent rows).
    """
    if A.size == 0:
        return 0
    if A.ndim != 2 or A.shape[1] != n:
        raise ValueError(
            f"A must be a 2-D array with {n} columns, got shape {A.shape}"
        )
    if USE_FAST_RANK:
        r = _rank_small(A, n)
        if r is not None:
            return r
    S = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(S > _SVD_THRESHOLD))


def intersect_subspaces(A: np.ndarray, B: np.ndarray, n: int) -> np.ndarray:
    """Basis for row(A) ∩ row(B) in R^n.

    Uses the identity: row(A) ∩ row(B) = null(null(A^T) | null(B^T))^T
    implemented via SVD-based null space computation.

    Parameters
    ----------
    A : np.ndarray
        Row-basis matrix for the first subspace (shape (dA, n)).
    B : np.ndarray
        Row-basis matrix for the second subspace (shape (dB, n)).
    n : int
        Ambient dimension.

    Returns
    -------
    np.ndarray
        Row-basis matrix for the intersection (shape (dim_intersection, n)).
    """
    dA = subspace_dim(A, n)
    dB = subspace_dim(B, n)

    # Trivial cases
    if dA == 0 or dB == 0:
        return np.empty((0, n), dtype=float)
    if dA == n:
        return subspace_basis(B, n)
    if dB == n:
        return subspace_basis(A, n)

    # Stack A and B; a vector v is in row(A) ∩ row(B) iff it can be written
    # as a linear combination of rows of A AND as a linear combination of
    # rows of B.  Equivalently, v is in the intersection iff [A; B]^T x = 0
    # has a solution that "agrees" — but the standard approach is:
    #
    # row(A) ∩ row(B) = {v : v ∈ row(A) and v ∈ row(B)}
    #
    # Method: find the null space of the stacked matrix [A; -B] restricted
    # to the first dA coordinates, then map back through A.
    #
    # Concretely: let M = [A^T | B^T] (n × (dA+dB)).  Then
    #   row(A) ∩ row(B) = row(A) ∩ row(B)
    # We use the formula: intersection = {A^T c : M^T [c; d] = 0 restricted
    # to first block} — but a cleaner approach:
    #
    # A vector v lies in row(A) ∩ row(B) iff it lies in row(A) and is
    # orthogonal to null(B^T)^perp... Let's use the textbook method:
    #
    # Compute basis for row(A) projected onto null(B)^perp.
    # Actually the cleanest SVD method:
    #   1. Get orthonormal basis for row(A): rows of Vt_A[:rA]
    #   2. Get orthonormal basis for row(B): rows of Vt_B[:rB]
    #   3. Compute SVD of Vt_A[:rA] @ Vt_B[:rB].T
    #   4. Singular values equal to 1 correspond to intersection directions.

    # Orthonormal bases
    _, SA, VtA = np.linalg.svd(A, full_matrices=False)
    rA = int(np.sum(SA > _SVD_THRESHOLD))
    QA = VtA[:rA]  # (rA, n) orthonormal rows spanning row(A)

    _, SB, VtB = np.linalg.svd(B, full_matrices=False)
    rB = int(np.sum(SB > _SVD_THRESHOLD))
    QB = VtB[:rB]  # (rB, n) orthonormal rows spanning row(B)

    # Compute the "principal angles" matrix
    M = QA @ QB.T  # (rA, rB)
    U, sigma, Vt2 = np.linalg.svd(M, full_matrices=False)

    # Directions with singular value ≈ 1 lie in the intersection
    mask = sigma > 1.0 - _SVD_THRESHOLD
    k = int(np.sum(mask))
    if k == 0:
        return np.empty((0, n), dtype=float)

    # The intersection basis vectors (in R^n) are U[:, :k].T @ QA
    # i.e., the first k left singular vectors expressed in the QA basis,
    # mapped back to R^n.
    basis = U[:, :k].T @ QA  # (k, n)
    return subspace_basis(basis, n)


def sum_subspaces(A: np.ndarray, B: np.ndarray, n: int) -> np.ndarray:
    """Basis for row(A) + row(B) in R^n.

    Stacks the two matrices and computes a reduced basis.

    Parameters
    ----------
    A : np.ndarray
        Row-basis matrix for the first subspace.
    B : np.ndarray
        Row-basis matrix for the second subspace.
    n : int
        Ambient dimension.

    Returns
    -------
    np.ndarray
        Row-basis matrix for the sum (shape (dim_sum, n)).
    """
    rows_A = A.shape[0] if A.ndim == 2 else 0
    rows_B = B.shape[0] if B.ndim == 2 else 0

    if rows_A == 0 and rows_B == 0:
        return np.empty((0, n), dtype=float)
    if rows_A == 0:
        return subspace_basis(B, n)
    if rows_B == 0:
        return subspace_basis(A, n)

    stacked = np.vstack([A, B])
    return subspace_basis(stacked, n)


# ---------------------------------------------------------------------------
# Fan data structure
# ---------------------------------------------------------------------------


class Fan:
    """Smooth complete fan for a toric surface.

    Attributes
    ----------
    rays : list[tuple[int, int]]
        Primitive integer vectors in Z² (generators of 1-dimensional cones).
    cones : list[tuple[int, int]]
        Maximal cones as ordered pairs of ray indices (counterclockwise order).
    pic_basis : list[str]
        Names for Pic(X) basis elements.
    ray_classes : dict[int, list[tuple[Fraction, int]]]
        D_ρ expressed in pic_basis: ray_index -> [(coeff, basis_index), ...].
    intersect : Callable[[list[Fraction], list[Fraction]], int]
        Intersection pairing on divisor classes expressed in pic_basis.
    """

    def __init__(
        self,
        rays: list[tuple[int, int]],
        cones: list[tuple[int, int]],
        pic_basis: list[str],
        ray_classes: dict[int, list[tuple[Fraction, int]]],
        intersect: Callable[[list[Fraction], list[Fraction]], int],
    ):
        self.rays = rays
        self.cones = cones
        self.pic_basis = pic_basis
        self.ray_classes = ray_classes
        self.intersect = intersect

    def is_smooth(self) -> bool:
        """Check |det(ray_i, ray_j)| == 1 for every maximal cone.

        A fan is smooth if and only if for each maximal cone σ = ⟨ρ_i, ρ_j⟩,
        the two primitive ray generators form a Z-basis of Z², which is
        equivalent to |det([ray_i | ray_j])| = 1.

        Returns
        -------
        bool
            True if the fan is smooth, False otherwise.
        """
        for i, j in self.cones:
            ray_i = self.rays[i]
            ray_j = self.rays[j]
            det = ray_i[0] * ray_j[1] - ray_i[1] * ray_j[0]
            if abs(det) != 1:
                return False
        return True

    def num_rays(self) -> int:
        """Return the number of rays in the fan."""
        return len(self.rays)

    def num_cones(self) -> int:
        """Return the number of maximal cones in the fan."""
        return len(self.cones)


# ---------------------------------------------------------------------------
# Klyachko filtration data structure
# ---------------------------------------------------------------------------


class KlyachkoFiltration:
    """Decreasing filtration E^ρ(i) for a single ray ρ.

    A Klyachko filtration associates to each integer i a subspace E^ρ(i) of
    the ambient vector space V = C^r, forming a decreasing chain:
        ... ⊇ E^ρ(i) ⊇ E^ρ(i+1) ⊇ ...

    Attributes
    ----------
    rank : int
        Ambient dimension r (so V = C^r).
    levels : dict[int, np.ndarray]
        Mapping from integer index i to a row-basis matrix for E^ρ(i).
        Only "jump" indices need to be specified.

    Convention
    ----------
    E^ρ(i) = V  for i ≤ min(keys)
    E^ρ(i) = 0  for i > max(keys)
    """

    def __init__(self, rank: int, levels: dict[int, np.ndarray]):
        """Initialize a Klyachko filtration.

        Parameters
        ----------
        rank : int
            Ambient vector space dimension r.
        levels : dict[int, np.ndarray]
            Mapping from integer index i to a row-basis matrix (numpy array)
            whose rows span E^ρ(i). Only jump indices need to be provided.
            An empty dict is treated as the trivial filtration (E^ρ(i) = V
            for all i).
        """
        self.rank = rank
        self.levels = levels

    def filtration_at(self, i: int) -> np.ndarray:
        """Return basis matrix for E^ρ(i).

        Follows the decreasing filtration convention:
        - If i ≤ min(keys): returns identity matrix (full space V).
        - If i > max(keys): returns empty matrix (zero subspace).
        - Otherwise: returns the basis at the largest key ≤ i.

        Parameters
        ----------
        i : int
            The filtration index.

        Returns
        -------
        np.ndarray
            Row-basis matrix for E^ρ(i). Shape is (dim, rank) where dim is
            the dimension of the subspace at index i.
        """
        n = self.rank

        # Trivial filtration (no jump indices): E^ρ(i) = V for all i
        if not self.levels:
            return np.eye(n)

        keys = sorted(self.levels.keys())
        min_key = keys[0]
        max_key = keys[-1]

        # Convention: E^ρ(i) = V for i ≤ min(keys)
        if i <= min_key:
            return np.eye(n)

        # Convention: E^ρ(i) = 0 for i > max(keys)
        if i > max_key:
            return np.empty((0, n), dtype=float)

        # Find the largest key ≤ i (the filtration is constant between jumps)
        # Since the filtration is decreasing and levels specify the value AT
        # each jump index, E^ρ(i) = E^ρ(k) where k is the largest key ≤ i.
        best_key = min_key
        for k in keys:
            if k <= i:
                best_key = k
            else:
                break

        return subspace_basis(self.levels[best_key], n)

    def support(self) -> range:
        """Range of indices where the filtration may jump.

        Returns the range from min(keys) to max(keys) + 1 (exclusive end),
        covering all indices where the filtration value is explicitly defined.
        For an empty levels dict, returns an empty range.

        Returns
        -------
        range
            Range object covering the jump indices.
        """
        if not self.levels:
            return range(0, 0)

        keys = sorted(self.levels.keys())
        return range(keys[0], keys[-1] + 1)

    def graded_dim(self, i: int) -> int:
        """Compute dim E^ρ(i) - dim E^ρ(i+1).

        This gives the dimension of the graded piece gr^ρ(i) = E^ρ(i)/E^ρ(i+1).

        Parameters
        ----------
        i : int
            The filtration index.

        Returns
        -------
        int
            The graded dimension at index i (always non-negative for a valid
            decreasing filtration).
        """
        dim_i = subspace_dim(self.filtration_at(i), self.rank)
        dim_i_plus_1 = subspace_dim(self.filtration_at(i + 1), self.rank)
        return dim_i - dim_i_plus_1


# ---------------------------------------------------------------------------
# Klyachko bundle data structure
# ---------------------------------------------------------------------------


class KlyachkoBundle:
    """A toric vector bundle specified by fan + filtrations.

    A Klyachko bundle on a smooth complete toric surface is determined by
    a fan (defining the surface), a rank r, and one decreasing filtration
    per ray of the fan.

    Attributes
    ----------
    fan : Fan
        The underlying toric surface fan.
    rank : int
        Bundle rank (dimension of the fibre).
    filtrations : dict[int, KlyachkoFiltration]
        Mapping from ray index to the corresponding Klyachko filtration.
    """

    def __init__(self, fan: Fan, rank: int, filtrations: dict[int, KlyachkoFiltration]):
        """Initialize a KlyachkoBundle with validation.

        Parameters
        ----------
        fan : Fan
            The toric surface fan.
        rank : int
            The rank of the vector bundle.
        filtrations : dict[int, KlyachkoFiltration]
            Mapping from ray index to KlyachkoFiltration. Must contain
            exactly one entry per ray in the fan, and each filtration's
            rank must equal the bundle rank.

        Raises
        ------
        ValueError
            If any filtration's rank does not match the bundle rank, or
            if a ray in the fan has no corresponding filtration.
        """
        # Validate rank consistency
        for ray_idx, filt in filtrations.items():
            if filt.rank != rank:
                raise ValueError(
                    f"Filtration rank {filt.rank} != bundle rank {rank}"
                )

        # Validate completeness (one filtration per ray)
        for i in range(fan.num_rays()):
            if i not in filtrations:
                raise ValueError(f"Missing filtration for ray {i}")

        self.fan = fan
        self.rank = rank
        self.filtrations = filtrations



# ---------------------------------------------------------------------------
# Convenience constructors
# ---------------------------------------------------------------------------


def fan_P2() -> Fan:
    """Standard fan for P² (projective plane).

    Rays: (1,0), (0,1), (-1,-1)
    Cones: [(0,1), (1,2), (2,0)] (counterclockwise order)
    Pic(P²) = Z·H with H² = 1.
    Each torus-invariant divisor D_ρ is linearly equivalent to H.
    """
    rays = [(1, 0), (0, 1), (-1, -1)]
    cones = [(0, 1), (1, 2), (2, 0)]
    pic_basis = ["H"]
    # Each D_ρ = H (all three boundary divisors are equivalent to H)
    ray_classes = {
        0: [(Fraction(1), 0)],
        1: [(Fraction(1), 0)],
        2: [(Fraction(1), 0)],
    }

    def intersect(d1: list[Fraction], d2: list[Fraction]) -> Fraction:
        """Intersection pairing on P²: (aH)·(bH) = ab since H²=1."""
        return d1[0] * d2[0]

    return Fan(rays, cones, pic_basis, ray_classes, intersect)


def fan_P1xP1() -> Fan:
    """Standard fan for P¹×P¹ (Hirzebruch surface F₀).

    Rays: (1,0), (-1,0), (0,1), (0,-1)
    Cones: [(0,2), (0,3), (1,2), (1,3)] (counterclockwise order)
    Pic(P¹×P¹) = Z·H₁ ⊕ Z·H₂ with H₁²=H₂²=0, H₁·H₂=1.
    D_0 = D_1 = H₁, D_2 = D_3 = H₂.
    """
    rays = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    cones = [(0, 2), (0, 3), (1, 2), (1, 3)]
    pic_basis = ["H1", "H2"]
    # D_0 = D_1 = H1 (index 0), D_2 = D_3 = H2 (index 1)
    ray_classes = {
        0: [(Fraction(1), 0)],
        1: [(Fraction(1), 0)],
        2: [(Fraction(1), 1)],
        3: [(Fraction(1), 1)],
    }

    def intersect(d1: list[Fraction], d2: list[Fraction]) -> Fraction:
        """Intersection pairing on P¹×P¹: (a₁H₁+a₂H₂)·(b₁H₁+b₂H₂) = a₁b₂+a₂b₁.

        Since H₁²=H₂²=0 and H₁·H₂=1.
        """
        return d1[0] * d2[1] + d1[1] * d2[0]

    return Fan(rays, cones, pic_basis, ray_classes, intersect)


def bundle_tangent_P2() -> KlyachkoBundle:
    """Tangent bundle TP² with standard Klyachko filtrations.

    The tangent bundle on P² has rank 2. The Klyachko filtrations are:
      - Ray 0 (1,0):  E^ρ₀(i) = C² for i ≤ 0, span{e₂} for i = 1, 0 for i ≥ 2
      - Ray 1 (0,1):  E^ρ₁(i) = C² for i ≤ 0, span{e₁} for i = 1, 0 for i ≥ 2
      - Ray 2 (-1,-1): E^ρ₂(i) = C² for i ≤ 0, span{(1,1)} for i = 1, 0 for i ≥ 2

    This gives c₁(TP²) = 3H and c₂(TP²) = 3.
    """
    fan = fan_P2()
    rank = 2

    # Ray 0: E^ρ(0) = C², E^ρ(1) = span{e₂}, E^ρ(2) = 0
    filt0 = KlyachkoFiltration(rank, {
        0: np.eye(2),
        1: np.array([[0.0, 1.0]]),
    })

    # Ray 1: E^ρ(0) = C², E^ρ(1) = span{e₁}, E^ρ(2) = 0
    filt1 = KlyachkoFiltration(rank, {
        0: np.eye(2),
        1: np.array([[1.0, 0.0]]),
    })

    # Ray 2: E^ρ(0) = C², E^ρ(1) = span{(1,1)}, E^ρ(2) = 0
    filt2 = KlyachkoFiltration(rank, {
        0: np.eye(2),
        1: np.array([[1.0, 1.0]]),
    })

    filtrations = {0: filt0, 1: filt1, 2: filt2}
    return KlyachkoBundle(fan, rank, filtrations)


def bundle_direct_sum_P1xP1(a1: int, b1: int, a2: int, b2: int) -> KlyachkoBundle:
    """O(a1,b1) ⊕ O(a2,b2) on P¹×P¹.

    Constructs the rank-2 direct sum of line bundles on P¹×P¹. The first
    basis vector e₁ corresponds to O(a1,b1) and e₂ to O(a2,b2).

    For a line bundle O(a,b) on P¹×P¹, the standard divisor representative
    is a·D₀ + b·D₂, giving filtration jump indices:
      - Ray 0: a    (coefficient of D₀)
      - Ray 1: 0    (coefficient of D₁)
      - Ray 2: b    (coefficient of D₂)
      - Ray 3: 0    (coefficient of D₃)

    For the direct sum, at each ray ρ with jump indices α₁ (for O(a1,b1))
    and α₂ (for O(a2,b2)):
      - E^ρ(i) = C² for i ≤ min(α₁, α₂)
      - E^ρ(i) = span{surviving basis vector} for min < i ≤ max
      - E^ρ(i) = 0 for i > max(α₁, α₂)

    Parameters
    ----------
    a1, b1 : int
        Bidegree of the first line bundle O(a1, b1).
    a2, b2 : int
        Bidegree of the second line bundle O(a2, b2).

    Returns
    -------
    KlyachkoBundle
        The rank-2 bundle O(a1,b1)⊕O(a2,b2) on P¹×P¹.
    """
    fan = fan_P1xP1()
    rank = 2

    # Jump indices for each line bundle at each ray
    # O(a,b) has divisor a·D₀ + b·D₂, so coefficients are:
    #   ray 0 -> a, ray 1 -> 0, ray 2 -> b, ray 3 -> 0
    jumps_1 = [a1, 0, b1, 0]  # jump indices for O(a1,b1)
    jumps_2 = [a2, 0, b2, 0]  # jump indices for O(a2,b2)

    filtrations = {}
    for ray_idx in range(4):
        alpha1 = jumps_1[ray_idx]
        alpha2 = jumps_2[ray_idx]

        if alpha1 == alpha2:
            # Both jump together: E^ρ(i) = C² for i ≤ α, 0 for i > α
            levels = {alpha1: np.eye(2)}
        elif alpha1 < alpha2:
            # e₁ drops out at α₁, e₂ survives until α₂
            # E^ρ(i) = C² for i ≤ α₁, span{e₂} for α₁ < i ≤ α₂, 0 for i > α₂
            # Key at α₁ gives E^ρ(α₁) = C² (full, since i ≤ min_key)
            # Key at α₁+1 gives E^ρ(α₁+1) = span{e₂} (where e₁ drops)
            # Key at α₂ gives E^ρ(α₂) = span{e₂}, and E^ρ(α₂+1) = 0 (i > max_key)
            if alpha1 + 1 == alpha2:
                levels = {
                    alpha1: np.eye(2),
                    alpha2: np.array([[0.0, 1.0]]),
                }
            else:
                levels = {
                    alpha1: np.eye(2),
                    alpha1 + 1: np.array([[0.0, 1.0]]),
                    alpha2: np.array([[0.0, 1.0]]),
                }
        else:
            # alpha1 > alpha2: e₂ drops out at α₂, e₁ survives until α₁
            # E^ρ(i) = C² for i ≤ α₂, span{e₁} for α₂ < i ≤ α₁, 0 for i > α₁
            if alpha2 + 1 == alpha1:
                levels = {
                    alpha2: np.eye(2),
                    alpha1: np.array([[1.0, 0.0]]),
                }
            else:
                levels = {
                    alpha2: np.eye(2),
                    alpha2 + 1: np.array([[1.0, 0.0]]),
                    alpha1: np.array([[1.0, 0.0]]),
                }

        filtrations[ray_idx] = KlyachkoFiltration(rank, levels)

    return KlyachkoBundle(fan, rank, filtrations)


# ---------------------------------------------------------------------------
# Chow ring (truncated at degree 2)
# ---------------------------------------------------------------------------


class ChowElement:
    """Element of A*(X) truncated at degree 2.

    On a smooth complete toric surface X, the Chow ring A*(X) has:
      - A^0(X) ≅ Z  (scalars)
      - A^1(X) ≅ Pic(X)  (divisor classes)
      - A^2(X) ≅ Z  (top degree, single generator)

    An element is represented as:
        deg0: Fraction                    # Scalar part
        deg1: list[Fraction]             # Coefficients in pic_basis
        deg2: Fraction                   # Top degree (single number on surface)

    Products use the intersection pairing to collapse deg1 × deg1 -> deg2.
    Higher degree terms vanish since dim X = 2.

    Attributes
    ----------
    fan : Fan
        Reference to the fan (needed for intersection pairing and pic_basis).
    deg0 : Fraction
        Degree 0 component.
    deg1 : list[Fraction]
        Degree 1 component as coefficients in the Picard basis.
    deg2 : Fraction
        Degree 2 component (top intersection number).
    """

    def __init__(self, fan: Fan):
        """Initialize a ChowElement as the multiplicative identity (1, 0, 0).

        Parameters
        ----------
        fan : Fan
            The toric surface fan (provides intersection pairing and pic_basis).
        """
        self.fan = fan
        self.deg0 = Fraction(1)
        self.deg1 = [Fraction(0)] * len(fan.pic_basis)
        self.deg2 = Fraction(0)

    def multiply(self, other: 'ChowElement') -> 'ChowElement':
        """Multiply two truncated Chow ring elements.

        The product in the truncated ring A*(X) up to degree 2 is:
          (a₀, a₁, a₂) · (b₀, b₁, b₂) = (a₀b₀, a₀b₁ + a₁b₀, a₀b₂ + a₂b₀ + a₁·b₁)

        where a₁·b₁ uses the intersection pairing to produce a degree-2 term.
        All terms of degree > 2 vanish on a surface.

        Parameters
        ----------
        other : ChowElement
            The other element to multiply with.

        Returns
        -------
        ChowElement
            The product in the truncated Chow ring.
        """
        result = ChowElement(self.fan)

        # deg0: scalar × scalar
        result.deg0 = self.deg0 * other.deg0

        # deg1: scalar × deg1 + deg1 × scalar
        result.deg1 = [
            self.deg0 * other.deg1[k] + self.deg1[k] * other.deg0
            for k in range(len(self.fan.pic_basis))
        ]

        # deg2: scalar × deg2 + deg2 × scalar + deg1 × deg1 (via intersection)
        result.deg2 = (
            self.deg0 * other.deg2
            + other.deg0 * self.deg2
            + self.fan.intersect(self.deg1, other.deg1)
        )

        return result

    def power(self, m: int) -> 'ChowElement':
        """Compute (1 + α)^m where α is the positive-degree part of self.

        Uses the exact expansion on a surface (where α³ = 0):
            (1 + α)^m = 1 + m·α + m(m-1)/2·α²

        Here α = (0, self.deg1, self.deg2) is the positive-degree part,
        and self.deg0 is assumed to be 1 (the element represents 1 + α).

        The degree-2 contribution of α² comes from the intersection pairing
        applied to self.deg1 with itself.

        Parameters
        ----------
        m : int
            The exponent (may be negative for correction terms).

        Returns
        -------
        ChowElement
            The element (1 + α)^m in the truncated Chow ring.
        """
        m_frac = Fraction(m)
        binom2 = Fraction(m * (m - 1), 2)

        result = ChowElement(self.fan)

        # deg0 = 1 (always for a Chern class factor)
        result.deg0 = Fraction(1)

        # deg1 = m · self.deg1
        result.deg1 = [m_frac * c for c in self.deg1]

        # deg2 = m · self.deg2 + m(m-1)/2 · (self.deg1 · self.deg1)
        self_intersection = self.fan.intersect(self.deg1, self.deg1)
        result.deg2 = m_frac * self.deg2 + binom2 * self_intersection

        return result

    @classmethod
    def from_divisor(cls, fan: Fan, coeffs: list[Fraction]) -> 'ChowElement':
        """Create 1 + D where D is a degree-1 element with given coefficients.

        This is the standard form for Chern class factors: each factor in
        the Klyachko product formula has the form (1 + i·D_ρ) which is a
        ChowElement with deg0=1, deg1=coefficients of i·D_ρ, deg2=0.

        Parameters
        ----------
        fan : Fan
            The toric surface fan.
        coeffs : list[Fraction]
            Coefficients of the divisor class D in the Picard basis.

        Returns
        -------
        ChowElement
            The element 1 + D in the truncated Chow ring.
        """
        elem = cls(fan)
        elem.deg1 = [Fraction(c) for c in coeffs]
        return elem


# ---------------------------------------------------------------------------
# Bifiltration computation
# ---------------------------------------------------------------------------


def compute_bifiltration(bundle: KlyachkoBundle, cone_index: int) -> dict[tuple[int, int], int]:
    """Compute multiplicities m_σ(i,j) for cone σ = ⟨ρ₁, ρ₂⟩.

    For a maximal cone σ with rays ρ₁ and ρ₂, the multiplicity is:
        m_σ(i,j) = dim(E^ρ₁(i) ∩ E^ρ₂(j))
                 - dim(E^ρ₁(i+1) ∩ E^ρ₂(j))
                 - dim(E^ρ₁(i) ∩ E^ρ₂(j+1))
                 + dim(E^ρ₁(i+1) ∩ E^ρ₂(j+1))

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.
    cone_index : int
        Index into bundle.fan.cones identifying the maximal cone.

    Returns
    -------
    dict[tuple[int, int], int]
        Mapping from (i, j) to m_σ(i,j) for nonzero entries only.
    """
    n = bundle.rank
    ray1_idx, ray2_idx = bundle.fan.cones[cone_index]
    filt1 = bundle.filtrations[ray1_idx]
    filt2 = bundle.filtrations[ray2_idx]

    # Determine the range of i values from filtration 1 support, extended by 1
    support1 = filt1.support()
    if len(support1) == 0:
        i_values = [0]
    else:
        i_values = list(range(support1.start - 1, support1.stop + 1))

    # Determine the range of j values from filtration 2 support, extended by 1
    support2 = filt2.support()
    if len(support2) == 0:
        j_values = [0]
    else:
        j_values = list(range(support2.start - 1, support2.stop + 1))

    result = {}
    for i in i_values:
        for j in j_values:
            # Compute the four intersection dimensions
            E1_i = filt1.filtration_at(i)
            E2_j = filt2.filtration_at(j)
            E1_ip1 = filt1.filtration_at(i + 1)
            E2_jp1 = filt2.filtration_at(j + 1)

            dim_ij = subspace_dim(intersect_subspaces(E1_i, E2_j, n), n)
            dim_ip1_j = subspace_dim(intersect_subspaces(E1_ip1, E2_j, n), n)
            dim_i_jp1 = subspace_dim(intersect_subspaces(E1_i, E2_jp1, n), n)
            dim_ip1_jp1 = subspace_dim(intersect_subspaces(E1_ip1, E2_jp1, n), n)

            m = dim_ij - dim_ip1_j - dim_i_jp1 + dim_ip1_jp1

            if m != 0:
                result[(i, j)] = m

    return result


def check_compatibility(bundle: KlyachkoBundle) -> bool:
    """Verify Σ_{i,j} m_σ(i,j) = rank(E) for all cones.

    The compatibility condition requires that for each maximal cone σ,
    the sum of all bifiltration multiplicities equals the bundle rank.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle to check.

    Returns
    -------
    bool
        True if all cones pass the compatibility check.

    Raises
    ------
    ValueError
        If the compatibility condition fails for any cone, with a message
        identifying the failing cone and the mismatch.
    """
    for cone_idx in range(bundle.fan.num_cones()):
        bif = compute_bifiltration(bundle, cone_idx)
        s = sum(bif.values())
        if s != bundle.rank:
            cone = bundle.fan.cones[cone_idx]
            raise ValueError(
                f"Compatibility check failed for cone {cone}: sum={s} != rank={bundle.rank}"
            )
    return True


def compute_chern_class(bundle: KlyachkoBundle) -> ChowElement:
    """Total Chern class via Klyachko product formula.

    c(E) = ∏_σ ∏_{(i,j)} (1 + i·D_ρ₁ + j·D_ρ₂)^{m_σ(i,j)}
         × ∏_ρ ∏_i (1 + i·D_ρ)^{−dim gr^ρ(i)}

    Returns ChowElement with c₀=1, c₁ in deg1, c₂ in deg2.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.

    Returns
    -------
    ChowElement
        The total Chern class truncated at degree 2.
    """
    fan = bundle.fan
    num_basis = len(fan.pic_basis)

    # Start with the multiplicative identity
    result = ChowElement(fan)

    # --- Cone contributions: ∏_σ ∏_{(i,j)} (1 + i·D_ρ₁ + j·D_ρ₂)^{m_σ(i,j)} ---
    for cone_idx in range(fan.num_cones()):
        bif = compute_bifiltration(bundle, cone_idx)
        rho1, rho2 = fan.cones[cone_idx]

        for (i, j), m in bif.items():
            if m == 0:
                continue

            # Compute divisor class coefficients: i·D_ρ₁ + j·D_ρ₂
            coeffs = [Fraction(0)] * num_basis
            for coeff, basis_idx in fan.ray_classes[rho1]:
                coeffs[basis_idx] += Fraction(i) * coeff
            for coeff, basis_idx in fan.ray_classes[rho2]:
                coeffs[basis_idx] += Fraction(j) * coeff

            # Create (1 + i·D_ρ₁ + j·D_ρ₂) and raise to power m
            factor = ChowElement.from_divisor(fan, coeffs)
            factor_powered = factor.power(m)

            # Multiply into result
            result = result.multiply(factor_powered)

    # --- Ray corrections: ∏_ρ ∏_i (1 + i·D_ρ)^{−dim gr^ρ(i)} ---
    for ray_idx in range(fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        support = filt.support()

        if len(support) == 0:
            continue

        # Iterate over the support range (and one beyond to catch the last graded piece)
        for i in range(support.start, support.stop + 1):
            gr_dim = filt.graded_dim(i)
            if gr_dim == 0:
                continue

            # Compute divisor class coefficients: i·D_ρ
            coeffs = [Fraction(0)] * num_basis
            for coeff, basis_idx in fan.ray_classes[ray_idx]:
                coeffs[basis_idx] += Fraction(i) * coeff

            # Create (1 + i·D_ρ) and raise to power -gr_dim
            factor = ChowElement.from_divisor(fan, coeffs)
            factor_powered = factor.power(-gr_dim)

            # Multiply into result
            result = result.multiply(factor_powered)

    return result


# ---------------------------------------------------------------------------
# Slope computation (Klyachko stability criterion)
# ---------------------------------------------------------------------------


def compute_h_weights(bundle: KlyachkoBundle, H: list[Fraction]) -> dict[int, Fraction]:
    """Compute h_ρ = H · D_ρ for each ray ρ.

    H is given as coefficients in the pic_basis. For each ray ρ, the
    torus-invariant divisor D_ρ is expressed in the pic_basis via
    fan.ray_classes[ρ], and h_ρ is the intersection number H · D_ρ.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle (provides the fan).
    H : list[Fraction]
        Ample divisor class as coefficients in the Picard basis.

    Returns
    -------
    dict[int, Fraction]
        Mapping from ray index to h_ρ = H · D_ρ.

    Raises
    ------
    ValueError
        If any h_ρ ≤ 0, indicating H is not ample.
    """
    fan = bundle.fan
    num_basis = len(fan.pic_basis)
    h_weights = {}

    for ray_idx in range(fan.num_rays()):
        # Build D_ρ as a list of Fractions in the pic_basis
        D_rho = [Fraction(0)] * num_basis
        for coeff, basis_idx in fan.ray_classes[ray_idx]:
            D_rho[basis_idx] += coeff

        # Compute h_ρ = H · D_ρ using the fan's intersection pairing
        h_rho = fan.intersect(H, D_rho)

        if h_rho <= 0:
            raise ValueError(
                f"Divisor is not ample: h_ρ={h_rho} for ray {ray_idx}"
            )

        h_weights[ray_idx] = h_rho

    return h_weights


def compute_mu(bundle: KlyachkoBundle, H: list[Fraction], W: np.ndarray) -> Fraction:
    """Compute the Klyachko slope μ_H(W) of a subspace W.

    The slope is defined as:
        μ_H(W) = (1/dim W) · Σ_ρ h_ρ · Σ_i i · (dim(W ∩ E^ρ(i)) - dim(W ∩ E^ρ(i+1)))

    This is the weighted degree of the induced filtration on W.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.
    H : list[Fraction]
        Ample divisor class as coefficients in the Picard basis.
    W : np.ndarray
        Row-basis matrix for the subspace W (shape (dim_W, rank)).

    Returns
    -------
    Fraction
        The slope μ_H(W).

    Raises
    ------
    ValueError
        If H is not ample (some h_ρ ≤ 0).
    """
    h_weights = compute_h_weights(bundle, H)
    n = bundle.rank
    dim_W = subspace_dim(W, n)

    if dim_W == 0:
        raise ValueError("Cannot compute slope of zero subspace")

    total = Fraction(0)

    for ray_idx in range(bundle.fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        support = filt.support()

        if len(support) == 0:
            continue

        # Iterate over the support range and one beyond to capture all graded pieces
        for i in range(support.start, support.stop + 1):
            # Compute dim(W ∩ E^ρ(i)) - dim(W ∩ E^ρ(i+1))
            E_i = filt.filtration_at(i)
            E_ip1 = filt.filtration_at(i + 1)

            W_cap_Ei = intersect_subspaces(W, E_i, n)
            W_cap_Eip1 = intersect_subspaces(W, E_ip1, n)

            gr_dim_W_i = subspace_dim(W_cap_Ei, n) - subspace_dim(W_cap_Eip1, n)

            if gr_dim_W_i != 0:
                total += h_weights[ray_idx] * Fraction(i) * Fraction(gr_dim_W_i)

    return total / Fraction(dim_W)


def compute_mu_total(bundle: KlyachkoBundle, H: list[Fraction]) -> Fraction:
    """Compute the slope μ_H(E) of the full bundle.

    The slope of the full bundle is:
        μ_H(E) = (1/rank E) · Σ_ρ h_ρ · Σ_i i · graded_dim_ρ(i)

    where graded_dim_ρ(i) = dim E^ρ(i) - dim E^ρ(i+1).

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.
    H : list[Fraction]
        Ample divisor class as coefficients in the Picard basis.

    Returns
    -------
    Fraction
        The slope μ_H(E) of the full bundle.

    Raises
    ------
    ValueError
        If H is not ample (some h_ρ ≤ 0).
    """
    h_weights = compute_h_weights(bundle, H)

    total = Fraction(0)

    for ray_idx in range(bundle.fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        support = filt.support()

        if len(support) == 0:
            continue

        # Iterate over the support range and one beyond to capture all graded pieces
        for i in range(support.start, support.stop + 1):
            gr_dim = filt.graded_dim(i)
            if gr_dim != 0:
                total += h_weights[ray_idx] * Fraction(i) * Fraction(gr_dim)

    return total / Fraction(bundle.rank)


def _subspace_in_list(W: np.ndarray, subspaces: list[np.ndarray], n: int) -> bool:
    """Check if subspace W is already represented in the list.

    Two subspaces are considered the same if they have the same dimension
    and their intersection has the same dimension (i.e., they span the
    same space).

    Parameters
    ----------
    W : np.ndarray
        Row-basis matrix for the subspace to check.
    subspaces : list[np.ndarray]
        List of row-basis matrices for existing subspaces.
    n : int
        Ambient dimension.

    Returns
    -------
    bool
        True if W is already represented in the list.
    """
    dim_W = subspace_dim(W, n)
    for S in subspaces:
        if subspace_dim(S, n) == dim_W:
            inter = intersect_subspaces(W, S, n)
            if subspace_dim(inter, n) == dim_W:
                return True
    return False


def generate_candidate_subspaces(bundle: KlyachkoBundle) -> list[np.ndarray]:
    """Generate candidate destabilizing subspaces.

    Collects all filtration steps E^ρ(i) for all rays ρ and all indices i
    in the support of each filtration, then closes the collection under
    pairwise intersection and sum. Iterates until no new subspaces are
    generated. Finally filters to proper nonzero subspaces (0 < dim < rank).

    Algorithm:
    1. Collect all filtration steps E^ρ(i) for all ρ, i
    2. Close under pairwise intersection and sum
    3. Iterate until no new subspaces are generated
    4. Filter to proper nonzero subspaces (0 < dim < rank)

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.

    Returns
    -------
    list[np.ndarray]
        List of basis matrices for candidate subspaces. Each entry is a
        row-basis matrix of shape (dim, rank) representing a proper nonzero
        subspace of the fibre.
    """
    n = bundle.rank
    subspaces: list[np.ndarray] = []

    # Step 1: Collect all filtration steps
    for ray_idx in range(bundle.fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        support = filt.support()

        if len(support) == 0:
            continue

        for i in support:
            basis = filt.filtration_at(i)
            if not _subspace_in_list(basis, subspaces, n):
                subspaces.append(basis)

    # Steps 2-3: Close under pairwise intersection and sum until stable
    changed = True
    while changed:
        changed = False
        current_count = len(subspaces)

        # Iterate over all pairs of subspaces in the current list
        new_subspaces: list[np.ndarray] = []
        for i in range(current_count):
            for j in range(i + 1, current_count):
                # Compute intersection
                inter = intersect_subspaces(subspaces[i], subspaces[j], n)
                if subspace_dim(inter, n) > 0:
                    if not _subspace_in_list(inter, subspaces, n) and not _subspace_in_list(inter, new_subspaces, n):
                        new_subspaces.append(inter)

                # Compute sum
                s = sum_subspaces(subspaces[i], subspaces[j], n)
                if subspace_dim(s, n) < n:
                    if not _subspace_in_list(s, subspaces, n) and not _subspace_in_list(s, new_subspaces, n):
                        new_subspaces.append(s)

        if new_subspaces:
            subspaces.extend(new_subspaces)
            changed = True

    # Step 4: Filter to proper nonzero subspaces (0 < dim < rank)
    result = []
    for S in subspaces:
        dim_S = subspace_dim(S, n)
        if 0 < dim_S < n:
            result.append(S)

    return result


def generic_subspace_slope(bundle: KlyachkoBundle, H: list[Fraction], d: int) -> Fraction:
    """Compute slope of a generic d-dimensional subspace.

    For a generic subspace W of dimension d, the expected intersection
    dimensions with filtration steps are given by:
        dim(W ∩ E^ρ(i)) = max(0, d + dim E^ρ(i) − r)

    This formula holds for subspaces in "general position" with respect
    to the filtration flags.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.
    H : list[Fraction]
        Ample divisor class as coefficients in the Picard basis.
    d : int
        Dimension of the generic subspace (1 ≤ d < rank).

    Returns
    -------
    Fraction
        The slope μ_H(W_generic) for a generic subspace of dimension d.

    Raises
    ------
    ValueError
        If H is not ample (some h_ρ ≤ 0).
    """
    h_weights = compute_h_weights(bundle, H)
    r = bundle.rank
    total = Fraction(0)

    for ray_idx in range(bundle.fan.num_rays()):
        filt = bundle.filtrations[ray_idx]
        support = filt.support()

        if len(support) == 0:
            continue

        # Iterate over the support range and one beyond to capture all graded pieces
        for i in range(support.start, support.stop + 1):
            dim_Ei = subspace_dim(filt.filtration_at(i), r)
            dim_Eip1 = subspace_dim(filt.filtration_at(i + 1), r)

            generic_dim_i = max(0, d + dim_Ei - r)
            generic_dim_ip1 = max(0, d + dim_Eip1 - r)

            gr_generic_i = generic_dim_i - generic_dim_ip1

            if gr_generic_i != 0:
                total += h_weights[ray_idx] * Fraction(i) * Fraction(gr_generic_i)

    return total / Fraction(d)


def is_stable(bundle: KlyachkoBundle, H: list[Fraction]) -> bool:
    """Check Klyachko stability: μ_H(W) < μ_H(E) for all proper nonzero W.

    Tests both candidate subspaces (from filtration lattice) and
    generic subspaces of each dimension 1, ..., r-1.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.
    H : list[Fraction]
        Ample divisor class as coefficients in the Picard basis.

    Returns
    -------
    bool
        True if the bundle is stable with respect to H.

    Raises
    ------
    ValueError
        If H is not ample (some h_ρ ≤ 0).
    """
    mu_total = compute_mu_total(bundle, H)

    # Check candidate subspaces from the filtration lattice
    candidates = generate_candidate_subspaces(bundle)
    for W in candidates:
        mu_W = compute_mu(bundle, H, W)
        if mu_W >= mu_total:
            return False

    # Check generic subspaces of each dimension 1, ..., r-1
    for d in range(1, bundle.rank):
        mu_generic = generic_subspace_slope(bundle, H, d)
        if mu_generic >= mu_total:
            return False

    return True


def is_semistable(bundle: KlyachkoBundle, H: list[Fraction]) -> bool:
    """Check Klyachko semistability: μ_H(W) ≤ μ_H(E) for all proper nonzero W.

    Tests both candidate subspaces (from filtration lattice) and
    generic subspaces of each dimension 1, ..., r-1.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.
    H : list[Fraction]
        Ample divisor class as coefficients in the Picard basis.

    Returns
    -------
    bool
        True if the bundle is semistable with respect to H.

    Raises
    ------
    ValueError
        If H is not ample (some h_ρ ≤ 0).
    """
    mu_total = compute_mu_total(bundle, H)

    # Check candidate subspaces from the filtration lattice
    candidates = generate_candidate_subspaces(bundle)
    for W in candidates:
        mu_W = compute_mu(bundle, H, W)
        if mu_W > mu_total:
            return False

    # Check generic subspaces of each dimension 1, ..., r-1
    for d in range(1, bundle.rank):
        mu_generic = generic_subspace_slope(bundle, H, d)
        if mu_generic > mu_total:
            return False

    return True


def find_destabilizing_subspace(bundle: KlyachkoBundle, H: list[Fraction]) -> Optional[np.ndarray]:
    """If not semistable, return a destabilizing subspace W with μ_H(W) > μ_H(E).

    Checks candidate subspaces from the filtration lattice first. If a
    candidate destabilizes, returns it. If no candidate destabilizes but
    a generic subspace slope exceeds μ_H(E), the bundle is not semistable
    but we cannot return a specific subspace — returns None in that case.

    Returns None if the bundle is semistable.

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle.
    H : list[Fraction]
        Ample divisor class as coefficients in the Picard basis.

    Returns
    -------
    Optional[np.ndarray]
        A row-basis matrix for a destabilizing subspace W with μ_H(W) > μ_H(E),
        or None if the bundle is semistable (or if destabilization is only
        detected via generic slopes).

    Raises
    ------
    ValueError
        If H is not ample (some h_ρ ≤ 0).
    """
    mu_total = compute_mu_total(bundle, H)

    # Check candidate subspaces — return the first destabilizing one
    candidates = generate_candidate_subspaces(bundle)
    for W in candidates:
        mu_W = compute_mu(bundle, H, W)
        if mu_W > mu_total:
            return W

    # Check generic subspaces as a safety net
    # If a generic slope destabilizes, we know it's not semistable but
    # cannot easily construct a specific destabilizing subspace
    for d in range(1, bundle.rank):
        mu_generic = generic_subspace_slope(bundle, H, d)
        if mu_generic > mu_total:
            # Bundle is not semistable, but we can't return a specific subspace
            # Return None to indicate destabilization detected but no explicit witness
            return None

    # Bundle is semistable — no destabilizing subspace exists
    return None


# ---------------------------------------------------------------------------
# Serialization
# ---------------------------------------------------------------------------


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

    Parameters
    ----------
    bundle : KlyachkoBundle
        The toric vector bundle to serialize.

    Returns
    -------
    dict
        A JSON-compatible dictionary representing the bundle.
    """
    fan = bundle.fan

    # Serialize rays as list of [x, y] pairs
    rays = [list(r) for r in fan.rays]

    # Serialize cones as list of [i, j] pairs
    cones = [list(c) for c in fan.cones]

    # Serialize pic_basis
    pic_basis = list(fan.pic_basis)

    # Serialize ray_classes: dict of str(ray_idx) -> list of [numerator, denominator, basis_idx]
    ray_classes_dict = {}
    for ray_idx, class_list in fan.ray_classes.items():
        serialized_class = []
        for coeff, basis_idx in class_list:
            serialized_class.append([coeff.numerator, coeff.denominator, basis_idx])
        ray_classes_dict[str(ray_idx)] = serialized_class

    # Compute intersect_matrix: k×k matrix where entry [i][j] = fan.intersect(e_i, e_j)
    # e_i is the i-th standard basis vector in the Picard group
    k = len(fan.pic_basis)
    intersect_matrix = []
    for i in range(k):
        row = []
        e_i = [Fraction(0)] * k
        e_i[i] = Fraction(1)
        for j in range(k):
            e_j = [Fraction(0)] * k
            e_j[j] = Fraction(1)
            pairing = fan.intersect(e_i, e_j)
            # Store as [numerator, denominator] to handle Fraction results
            if isinstance(pairing, Fraction):
                row.append([pairing.numerator, pairing.denominator])
            else:
                row.append([int(pairing), 1])
        intersect_matrix.append(row)

    fan_dict = {
        "rays": rays,
        "cones": cones,
        "pic_basis": pic_basis,
        "ray_classes": ray_classes_dict,
        "intersect_matrix": intersect_matrix,
    }

    # Serialize filtrations: dict of str(ray_idx) -> {"levels": dict of str(i) -> nested list}
    filtrations_dict = {}
    for ray_idx, filt in bundle.filtrations.items():
        levels_dict = {}
        for level_idx, basis_matrix in filt.levels.items():
            # Convert numpy array to nested list
            if basis_matrix.size == 0:
                levels_dict[str(level_idx)] = []
            else:
                levels_dict[str(level_idx)] = basis_matrix.tolist()
        filtrations_dict[str(ray_idx)] = {"levels": levels_dict}

    return {
        "fan": fan_dict,
        "rank": bundle.rank,
        "filtrations": filtrations_dict,
    }


def bundle_from_dict(d: dict) -> KlyachkoBundle:
    """Deserialize a JSON-compatible dict to a KlyachkoBundle.

    Parameters
    ----------
    d : dict
        A JSON-compatible dictionary in the format produced by bundle_to_dict.

    Returns
    -------
    KlyachkoBundle
        The deserialized toric vector bundle.

    Raises
    ------
    ValueError
        If the input dict is malformed (missing keys, invalid types, etc.).
    """
    # Validate top-level keys
    if not isinstance(d, dict):
        raise ValueError("Input must be a dictionary")

    for key in ("fan", "rank", "filtrations"):
        if key not in d:
            raise ValueError(f"Missing required key: '{key}'")

    fan_dict = d["fan"]
    if not isinstance(fan_dict, dict):
        raise ValueError("'fan' must be a dictionary")

    for key in ("rays", "cones", "pic_basis", "ray_classes", "intersect_matrix"):
        if key not in fan_dict:
            raise ValueError(f"Missing required key in 'fan': '{key}'")

    # Parse rank
    rank = d["rank"]
    if not isinstance(rank, int) or rank < 1:
        raise ValueError(f"'rank' must be a positive integer, got {rank!r}")

    # Parse rays
    rays_raw = fan_dict["rays"]
    if not isinstance(rays_raw, list):
        raise ValueError("'fan.rays' must be a list")
    rays = []
    for i, ray in enumerate(rays_raw):
        if not isinstance(ray, (list, tuple)) or len(ray) != 2:
            raise ValueError(f"Ray {i} must be a list/tuple of length 2, got {ray!r}")
        try:
            rays.append((int(ray[0]), int(ray[1])))
        except (TypeError, ValueError) as e:
            raise ValueError(f"Ray {i} contains non-integer values: {ray!r}") from e

    # Parse cones
    cones_raw = fan_dict["cones"]
    if not isinstance(cones_raw, list):
        raise ValueError("'fan.cones' must be a list")
    cones = []
    for i, cone in enumerate(cones_raw):
        if not isinstance(cone, (list, tuple)) or len(cone) != 2:
            raise ValueError(f"Cone {i} must be a list/tuple of length 2, got {cone!r}")
        try:
            cones.append((int(cone[0]), int(cone[1])))
        except (TypeError, ValueError) as e:
            raise ValueError(f"Cone {i} contains non-integer values: {cone!r}") from e

    # Parse pic_basis
    pic_basis = fan_dict["pic_basis"]
    if not isinstance(pic_basis, list):
        raise ValueError("'fan.pic_basis' must be a list")
    for i, name in enumerate(pic_basis):
        if not isinstance(name, str):
            raise ValueError(f"pic_basis[{i}] must be a string, got {name!r}")

    # Parse ray_classes
    ray_classes_raw = fan_dict["ray_classes"]
    if not isinstance(ray_classes_raw, dict):
        raise ValueError("'fan.ray_classes' must be a dictionary")
    ray_classes = {}
    for ray_idx_str, class_list in ray_classes_raw.items():
        try:
            ray_idx = int(ray_idx_str)
        except (TypeError, ValueError) as e:
            raise ValueError(f"ray_classes key must be an integer string, got {ray_idx_str!r}") from e
        if not isinstance(class_list, list):
            raise ValueError(f"ray_classes[{ray_idx_str}] must be a list")
        parsed_class = []
        for j, entry in enumerate(class_list):
            if not isinstance(entry, (list, tuple)) or len(entry) != 3:
                raise ValueError(
                    f"ray_classes[{ray_idx_str}][{j}] must be [num, den, basis_idx], got {entry!r}"
                )
            try:
                num = int(entry[0])
                den = int(entry[1])
                basis_idx = int(entry[2])
            except (TypeError, ValueError) as e:
                raise ValueError(
                    f"ray_classes[{ray_idx_str}][{j}] contains non-integer values: {entry!r}"
                ) from e
            if den == 0:
                raise ValueError(
                    f"ray_classes[{ray_idx_str}][{j}] has zero denominator"
                )
            parsed_class.append((Fraction(num, den), basis_idx))
        ray_classes[ray_idx] = parsed_class

    # Parse intersect_matrix and build intersection function
    intersect_matrix_raw = fan_dict["intersect_matrix"]
    if not isinstance(intersect_matrix_raw, list):
        raise ValueError("'fan.intersect_matrix' must be a list")
    k = len(pic_basis)
    if len(intersect_matrix_raw) != k:
        raise ValueError(
            f"intersect_matrix must be {k}×{k}, got {len(intersect_matrix_raw)} rows"
        )
    intersect_matrix = []
    for i, row in enumerate(intersect_matrix_raw):
        if not isinstance(row, list) or len(row) != k:
            raise ValueError(
                f"intersect_matrix row {i} must have {k} entries, got {row!r}"
            )
        parsed_row = []
        for j, entry in enumerate(row):
            if isinstance(entry, (list, tuple)) and len(entry) == 2:
                # [numerator, denominator] format
                try:
                    parsed_row.append(Fraction(int(entry[0]), int(entry[1])))
                except (TypeError, ValueError) as e:
                    raise ValueError(
                        f"intersect_matrix[{i}][{j}] contains invalid values: {entry!r}"
                    ) from e
            elif isinstance(entry, (int, float)):
                parsed_row.append(Fraction(entry))
            else:
                raise ValueError(
                    f"intersect_matrix[{i}][{j}] must be [num, den] or a number, got {entry!r}"
                )
        intersect_matrix.append(parsed_row)

    # Build intersection function from the matrix
    def intersect(d1: list[Fraction], d2: list[Fraction]) -> Fraction:
        """Intersection pairing computed from stored matrix."""
        result = Fraction(0)
        for i in range(k):
            for j in range(k):
                result += d1[i] * d2[j] * intersect_matrix[i][j]
        return result

    # Construct the Fan
    fan = Fan(rays, cones, pic_basis, ray_classes, intersect)

    # Parse filtrations
    filtrations_raw = d["filtrations"]
    if not isinstance(filtrations_raw, dict):
        raise ValueError("'filtrations' must be a dictionary")

    filtrations = {}
    for ray_idx_str, filt_dict in filtrations_raw.items():
        try:
            ray_idx = int(ray_idx_str)
        except (TypeError, ValueError) as e:
            raise ValueError(f"filtrations key must be an integer string, got {ray_idx_str!r}") from e

        if not isinstance(filt_dict, dict) or "levels" not in filt_dict:
            raise ValueError(f"filtrations[{ray_idx_str}] must be a dict with 'levels' key")

        levels_raw = filt_dict["levels"]
        if not isinstance(levels_raw, dict):
            raise ValueError(f"filtrations[{ray_idx_str}]['levels'] must be a dictionary")

        levels = {}
        for level_idx_str, matrix_data in levels_raw.items():
            try:
                level_idx = int(level_idx_str)
            except (TypeError, ValueError) as e:
                raise ValueError(
                    f"filtrations[{ray_idx_str}].levels key must be an integer string, got {level_idx_str!r}"
                ) from e

            if not isinstance(matrix_data, list):
                raise ValueError(
                    f"filtrations[{ray_idx_str}].levels[{level_idx_str}] must be a list"
                )

            if len(matrix_data) == 0:
                levels[level_idx] = np.empty((0, rank), dtype=float)
            else:
                try:
                    arr = np.array(matrix_data, dtype=float)
                except (TypeError, ValueError) as e:
                    raise ValueError(
                        f"filtrations[{ray_idx_str}].levels[{level_idx_str}] contains invalid array data"
                    ) from e
                if arr.ndim != 2 or arr.shape[1] != rank:
                    raise ValueError(
                        f"filtrations[{ray_idx_str}].levels[{level_idx_str}] must be a matrix with {rank} columns, "
                        f"got shape {arr.shape}"
                    )
                levels[level_idx] = arr

        filtrations[ray_idx] = KlyachkoFiltration(rank, levels)

    return KlyachkoBundle(fan, rank, filtrations)


# ---------------------------------------------------------------------------
# Cross-validation helper: convert check_destabilizing.py parametrization
# ---------------------------------------------------------------------------


def bundle_from_check_destabilizing_params(
    i_f: int, i_pf: int,
    i_mf: int, i_pmf: int,
    i_s: int, i_ps: int,
    i_ms: int, i_pms: int,
    subspaces: dict[int, int],
) -> KlyachkoBundle:
    """Convert check_destabilizing.py bundle parametrization to a KlyachkoBundle.

    The check_destabilizing.py parametrizes rank-2 bundles on P¹×P¹ by:
    - Jump indices (i_rho, i'_rho) for each ray, with i_rho <= i'_rho.
    - A subspace configuration dict mapping ray_index -> label (int).
      Two rays with the same label share the same 1-dim intermediate subspace.

    For a ray with i_rho < i'_rho, the filtration has:
      E^ρ(i) = C² for i ≤ i_rho
      E^ρ(i) = L_rho (1-dim) for i_rho < i ≤ i'_rho
      E^ρ(i) = 0 for i > i'_rho

    For a ray with i_rho == i'_rho, the filtration jumps directly V → 0:
      E^ρ(i) = C² for i ≤ i_rho
      E^ρ(i) = 0 for i > i_rho

    The subspace choice uses fixed line directions in C² for each label:
      label 0 → e1 = [1, 0]
      label 1 → e2 = [0, 1]
      label 2 → [1, 1]
      label 3 → [1, -1]

    Parameters
    ----------
    i_f, i_pf : int
        Jump indices for ray 0 (direction (1,0)). i_f <= i_pf.
    i_mf, i_pmf : int
        Jump indices for ray 1 (direction (-1,0)). i_mf <= i_pmf.
    i_s, i_ps : int
        Jump indices for ray 2 (direction (0,1)). i_s <= i_ps.
    i_ms, i_pms : int
        Jump indices for ray 3 (direction (0,-1)). i_ms <= i_pms.
    subspaces : dict[int, int]
        Maps ray_index -> label for rays with intermediate steps (i_rho < i'_rho).
        Rays with i_rho == i'_rho need not be present.

    Returns
    -------
    KlyachkoBundle
        A rank-2 bundle on P¹×P¹ corresponding to the given parameters.
    """
    fan = fan_P1xP1()
    rank = 2

    # Fixed line directions for each subspace label
    _label_to_vector = {
        0: np.array([[1.0, 0.0]]),
        1: np.array([[0.0, 1.0]]),
        2: np.array([[1.0, 1.0]]),
        3: np.array([[1.0, -1.0]]),
    }

    ray_jumps = [
        (0, i_f, i_pf),
        (1, i_mf, i_pmf),
        (2, i_s, i_ps),
        (3, i_ms, i_pms),
    ]

    filtrations = {}
    for ray_idx, low, high in ray_jumps:
        if low == high:
            # Single jump V → 0 at low
            levels = {low: np.eye(2)}
        else:
            # Intermediate step: E^ρ goes C² → L → 0
            label = subspaces[ray_idx]
            L = _label_to_vector[label]

            if low + 1 == high:
                # Only one intermediate index
                levels = {low: np.eye(2), high: L}
            else:
                # Multiple intermediate indices: need keys at low, low+1, and high
                levels = {low: np.eye(2), low + 1: L, high: L}

        filtrations[ray_idx] = KlyachkoFiltration(rank, levels)

    return KlyachkoBundle(fan, rank, filtrations)


# ---------------------------------------------------------------------------
# Cohomology of divisors on smooth complete toric surfaces
# ---------------------------------------------------------------------------


def _lattice_points_in_polygon(fan: Fan, a_coeffs: list[int]) -> int:
    """Count lattice points in the polytope P_D = {m in M_R : <m, u_rho> >= -a_rho}.

    For a toric surface, M = Z^2, and the polytope is an intersection of
    half-planes. We enumerate lattice points in a bounding box and count
    those satisfying all inequalities.

    Parameters
    ----------
    fan : Fan
        The toric surface fan.
    a_coeffs : list[int]
        The divisor D = sum a_rho * D_rho, given as [a_0, a_1, ...] one per ray.

    Returns
    -------
    int
        Number of lattice points |P_D ∩ Z^2|.
    """
    n_rays = fan.num_rays()
    rays = fan.rays

    # Find a bounding box. The polytope is:
    #   {(x,y) : rays[i][0]*x + rays[i][1]*y >= -a_coeffs[i] for all i}
    # Use a generous bound based on a_coeffs values.
    bound = max(abs(a) for a in a_coeffs) * max(n_rays, 3) + 10

    count = 0
    for x in range(-bound, bound + 1):
        for y in range(-bound, bound + 1):
            valid = True
            for i in range(n_rays):
                rx, ry = rays[i]
                if rx * x + ry * y < -a_coeffs[i]:
                    valid = False
                    break
            if valid:
                count += 1
    return count


def compute_divisor_cohomology(fan: Fan, a_coeffs: list[int]) -> tuple[int, int, int]:
    """Compute H^i(X, O(D)) for a torus-invariant divisor on a smooth complete toric surface.

    Uses:
      - H^0 = lattice points in P_D
      - H^2 = lattice points in P_{K-D} (Serre duality)
      - chi(O(D)) = (D^2 - D.K)/2 + 1  (Noether/Riemann-Roch for rational surfaces)
      - H^1 = H^0 + H^2 - chi

    where K_X = -sum D_rho is the canonical divisor.

    Parameters
    ----------
    fan : Fan
        A smooth complete toric surface fan.
    a_coeffs : list[int]
        The divisor D = sum a_rho * D_rho. One integer per ray.

    Returns
    -------
    tuple[int, int, int]
        (h0, h1, h2) = dimensions of H^0, H^1, H^2.

    Raises
    ------
    ValueError
        If len(a_coeffs) != number of rays.
    """
    if len(a_coeffs) != fan.num_rays():
        raise ValueError(f"Need {fan.num_rays()} coefficients (one per ray), got {len(a_coeffs)}")

    n_rays = fan.num_rays()
    k = len(fan.pic_basis)

    # Compute D in Picard basis
    D_class = [Fraction(0)] * k
    for rho in range(n_rays):
        for coeff, basis_idx in fan.ray_classes[rho]:
            D_class[basis_idx] += Fraction(a_coeffs[rho]) * coeff

    # Compute K_X = -sum D_rho in Picard basis
    K_class = [Fraction(0)] * k
    for rho in range(n_rays):
        for coeff, basis_idx in fan.ray_classes[rho]:
            K_class[basis_idx] -= coeff

    # D^2 using intersection pairing
    D_sq = fan.intersect(D_class, D_class)

    # D . K
    D_dot_K = fan.intersect(D_class, K_class)

    # Euler characteristic: chi(O(D)) = (D^2 - D.K)/2 + 1
    chi = (D_sq - D_dot_K) / 2 + 1
    chi = int(chi)

    # H^0 = lattice points in P_D
    h0 = _lattice_points_in_polygon(fan, a_coeffs)

    # H^2 = H^0(X, O(K-D)) via Serre duality
    # (K-D) in ray coordinates: coefficient at rho is -1 - a_rho
    KmD_a_coeffs = [-1 - a_coeffs[i] for i in range(n_rays)]
    h2 = _lattice_points_in_polygon(fan, KmD_a_coeffs)

    # H^1 from Euler characteristic
    h1 = h0 + h2 - chi

    return (h0, h1, h2)


# ---------------------------------------------------------------------------
# Polytope computation for toric divisors
# ---------------------------------------------------------------------------


def compute_polytope_vertices(fan: Fan, a_coeffs: list[int]) -> list[tuple[Fraction, Fraction]]:
    """Compute the vertices of the polytope P_D associated to a divisor.

    P_D = { m in M_R : <m, u_rho> >= -a_rho for all rho }

    For each maximal cone sigma = <u_i, u_j>, the candidate vertex is the
    unique point where both inequalities are tight:
        <m, u_i> = -a_i  and  <m, u_j> = -a_j

    Only vertices that satisfy all OTHER inequalities are actual vertices
    of P_D (otherwise the polytope is smaller than the fan suggests).

    Parameters
    ----------
    fan : Fan
        A smooth complete toric surface fan.
    a_coeffs : list[int]
        Divisor D = sum a_rho * D_rho, one integer per ray.

    Returns
    -------
    list[tuple[Fraction, Fraction]]
        Vertices of P_D in counterclockwise order (following cone order).
        Each vertex corresponds to a maximal cone. If a vertex doesn't
        satisfy all inequalities, it's still included but marked as None
        in the is_ample check.
    """
    if len(a_coeffs) != fan.num_rays():
        raise ValueError(f"Need {fan.num_rays()} coefficients, got {len(a_coeffs)}")

    vertices = []
    for cone_idx, (i, j) in enumerate(fan.cones):
        # Solve: u_i · m = -a_i, u_j · m = -a_j
        # System: [[u_i[0], u_i[1]], [u_j[0], u_j[1]]] @ [x, y]^T = [-a_i, -a_j]^T
        ui = fan.rays[i]
        uj = fan.rays[j]

        det = Fraction(ui[0] * uj[1] - ui[1] * uj[0])
        if det == 0:
            raise ValueError(
                f"Cone ({i},{j}) has degenerate rays (det=0). Fan not smooth?"
            )

        # Cramer's rule
        rhs_i = Fraction(-a_coeffs[i])
        rhs_j = Fraction(-a_coeffs[j])

        x = (rhs_i * uj[1] - rhs_j * ui[1]) / det
        y = (ui[0] * rhs_j - uj[0] * rhs_i) / det

        vertices.append((x, y))

    return vertices


def is_ample_from_polytope(fan: Fan, a_coeffs: list[int]) -> tuple[bool, str]:
    """Check if divisor D is ample by verifying each vertex satisfies all inequalities strictly.

    D is ample iff for each maximal cone sigma = <u_i, u_j>, the vertex v_sigma
    satisfies <v_sigma, u_rho> > -a_rho for all rho NOT in sigma.

    This is equivalent to the normal fan of P_D being equal to the original fan.

    Parameters
    ----------
    fan : Fan
        A smooth complete toric surface fan.
    a_coeffs : list[int]
        Divisor D = sum a_rho * D_rho, one integer per ray.

    Returns
    -------
    tuple[bool, str]
        (is_ample, reason). If not ample, reason explains which inequality fails.
    """
    if len(a_coeffs) != fan.num_rays():
        raise ValueError(f"Need {fan.num_rays()} coefficients, got {len(a_coeffs)}")

    vertices = compute_polytope_vertices(fan, a_coeffs)

    for cone_idx, (i, j) in enumerate(fan.cones):
        vx, vy = vertices[cone_idx]

        # Check all OTHER rays
        for rho in range(fan.num_rays()):
            if rho == i or rho == j:
                continue
            u_rho = fan.rays[rho]
            lhs = Fraction(u_rho[0]) * vx + Fraction(u_rho[1]) * vy
            bound = Fraction(-a_coeffs[rho])
            if lhs <= bound:
                return (False,
                    f"Vertex {cone_idx} (cone ({i},{j})) at ({vx},{vy}): "
                    f"<v, u_{rho}> = {lhs} <= {bound} = -a_{rho}. "
                    f"Not strictly interior to halfplane for ray {rho}."
                )

    return (True, "All vertices strictly satisfy non-adjacent inequalities.")


def compute_normal_fan_from_vertices(vertices: list[tuple[Fraction, Fraction]]) -> list[tuple[int, int]]:
    """Compute inward normal vectors of a convex polygon from its vertices.

    Given vertices, we first sort them in counterclockwise order around their
    centroid, then compute the inward normal of each edge. These normals are
    the ray generators of the normal fan.

    Parameters
    ----------
    vertices : list[tuple[Fraction, Fraction]]
        Polygon vertices (any order — will be sorted CCW).

    Returns
    -------
    list[tuple[int, int]]
        Primitive inward normal vectors for each edge, in CCW order.
    """
    from math import gcd, atan2

    if len(vertices) < 3:
        return []

    # Sort vertices CCW around centroid
    n = len(vertices)
    cx = sum(float(v[0]) for v in vertices) / n
    cy = sum(float(v[1]) for v in vertices) / n

    indexed = [(atan2(float(v[1]) - cy, float(v[0]) - cx), v) for v in vertices]
    indexed.sort(key=lambda t: t[0])
    sorted_verts = [v for _, v in indexed]

    # Remove duplicates (degenerate cases)
    unique_verts = []
    for v in sorted_verts:
        if not unique_verts or v != unique_verts[-1]:
            unique_verts.append(v)
    sorted_verts = unique_verts
    n = len(sorted_verts)

    if n < 2:
        return []

    normals = []
    for idx in range(n):
        v_curr = sorted_verts[idx]
        v_next = sorted_verts[(idx + 1) % n]

        # Edge direction
        dx = v_next[0] - v_curr[0]
        dy = v_next[1] - v_curr[1]

        # Inward normal for CCW polygon: (-dy, dx)
        nx = -dy
        ny = dx

        # Reduce to primitive integer vector
        if isinstance(nx, Fraction):
            common_den = nx.denominator * ny.denominator // gcd(nx.denominator, ny.denominator)
            nx_int = int(nx * common_den)
            ny_int = int(ny * common_den)
        else:
            nx_int = int(nx)
            ny_int = int(ny)

        if nx_int == 0 and ny_int == 0:
            normals.append((0, 0))
            continue

        g = gcd(abs(nx_int), abs(ny_int))
        normals.append((nx_int // g, ny_int // g))

    return normals


def polytope_lattice_points(fan: Fan, a_coeffs: list[int]) -> list[tuple[int, int]]:
    """List all lattice points in P_D.

    Parameters
    ----------
    fan : Fan
        A smooth complete toric surface fan.
    a_coeffs : list[int]
        Divisor D = sum a_rho * D_rho.

    Returns
    -------
    list[tuple[int, int]]
        All integer points (x, y) satisfying <(x,y), u_rho> >= -a_rho for all rho.
    """
    if len(a_coeffs) != fan.num_rays():
        raise ValueError(f"Need {fan.num_rays()} coefficients, got {len(a_coeffs)}")

    vertices = compute_polytope_vertices(fan, a_coeffs)

    # Bounding box from vertices
    if not vertices:
        return []

    xs = [float(v[0]) for v in vertices]
    ys = [float(v[1]) for v in vertices]
    x_min = int(np.floor(min(xs))) - 1
    x_max = int(np.ceil(max(xs))) + 1
    y_min = int(np.floor(min(ys))) - 1
    y_max = int(np.ceil(max(ys))) + 1

    points = []
    for x in range(x_min, x_max + 1):
        for y in range(y_min, y_max + 1):
            valid = True
            for rho in range(fan.num_rays()):
                rx, ry = fan.rays[rho]
                if rx * x + ry * y < -a_coeffs[rho]:
                    valid = False
                    break
            if valid:
                points.append((x, y))

    return points


def format_polytope_info(fan: Fan, a_coeffs: list[int]) -> str:
    """Format polytope computation results as a text block."""
    lines = []

    # Vertices
    vertices = compute_polytope_vertices(fan, a_coeffs)
    lines.append("═══ POLYTOPE P_D ═══")
    lines.append(f"  D = ray coefficients {a_coeffs}")
    lines.append(f"  Vertices ({len(vertices)}):")
    for idx, (vx, vy) in enumerate(vertices):
        cone = fan.cones[idx]
        lines.append(f"    v_{idx} = ({vx}, {vy})  [cone ({cone[0]},{cone[1]})]")
    lines.append("")

    # Ampleness
    is_ample, reason = is_ample_from_polytope(fan, a_coeffs)
    lines.append(f"  Ample: {'YES ✓' if is_ample else 'NO ✗'}")
    if not is_ample:
        lines.append(f"    {reason}")
    lines.append("")

    # Normal fan recovery
    normals = compute_normal_fan_from_vertices(vertices)
    lines.append(f"  Normal fan rays (from edges):")
    for idx, n in enumerate(normals):
        lines.append(f"    edge {idx}→{(idx+1) % len(vertices)}: normal = {n}")

    # Check if normals match original rays
    ray_set = set(fan.rays)
    normal_set = set(normals)
    if ray_set == normal_set:
        lines.append(f"  ✓ Normal fan recovers the original fan.")
    else:
        missing = ray_set - normal_set
        extra = normal_set - ray_set
        if missing:
            lines.append(f"  ✗ Missing rays: {missing}")
        if extra:
            lines.append(f"  ✗ Extra normals: {extra}")
    lines.append("")

    # Lattice points
    points = polytope_lattice_points(fan, a_coeffs)
    lines.append(f"  Lattice points: {len(points)}  (= h⁰(X, O(D)))")
    if len(points) <= 20:
        for p in points:
            lines.append(f"    {p}")
    else:
        for p in points[:10]:
            lines.append(f"    {p}")
        lines.append(f"    ... ({len(points) - 10} more)")

    return "\n".join(lines)
