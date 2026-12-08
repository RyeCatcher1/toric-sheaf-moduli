"""
Compute the total Chern class of a toric vector bundle on a smooth complete
toric surface from its Klyachko filtration data.

Formula:
  c(E) = prod_{sigma in Sigma(2)} prod_{(i,j)} (1 + i*D_rho1 + j*D_rho2)^{m_sigma(i,j)}
       * prod_{rho in Sigma(1)} prod_i (1 + i*D_rho)^{-dim gr^rho(i)}

The multiplicities m_sigma(i,j) are:
  m_sigma(i,j) = dim [ (E^rho1(i) cap E^rho2(j))
                     / ( (E^rho1(i+1) cap E^rho2(j)) + (E^rho1(i) cap E^rho2(j+1)) ) ]

Input: Klyachko filtrations as subspaces of a fixed fiber V = C^r.
Output: Chern class expressed in the Chow ring A*(X).
"""
# --- consola UTF-8 (cp1252 revienta con no-ASCII) ---
try:
    import sys as _sys
    _sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    _sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


import numpy as np
from itertools import product as iprod
from fractions import Fraction


# ─────────────────────────────────────────────────────────────────────────────
# Linear algebra helpers (exact arithmetic with fractions for small examples,
# or floating point for larger ones)
# ─────────────────────────────────────────────────────────────────────────────

def _rref(M):
    """Row reduce matrix M (numpy float) and return (rref, pivot_cols)."""
    M = M.copy().astype(float)
    rows, cols = M.shape
    if rows == 0 or cols == 0:
        return M, []
    pivot_row = 0
    pivot_cols = []
    for col in range(cols):
        if pivot_row >= rows:
            break
        # Find pivot
        max_row = pivot_row
        for r in range(pivot_row + 1, rows):
            if abs(M[r, col]) > abs(M[max_row, col]):
                max_row = r
        if abs(M[max_row, col]) < 1e-10:
            continue
        M[[pivot_row, max_row]] = M[[max_row, pivot_row]]
        M[pivot_row] /= M[pivot_row, col]
        for r in range(rows):
            if r != pivot_row and abs(M[r, col]) > 1e-10:
                M[r] -= M[r, col] * M[pivot_row]
        pivot_cols.append(col)
        pivot_row += 1
    return M[:pivot_row], pivot_cols


def subspace_basis(vectors, ambient_dim):
    """Return a row-echelon basis for the span of row vectors."""
    if len(vectors) == 0 or ambient_dim == 0:
        return np.zeros((0, ambient_dim), dtype=float)
    M = np.array(vectors, dtype=float).reshape(-1, ambient_dim)
    if M.shape[0] == 0:
        return np.zeros((0, ambient_dim), dtype=float)
    basis, _ = _rref(M)
    return basis


def intersect_subspaces(A, B, n):
    """Basis for intersection of row-spaces of A and B in R^n."""
    A = subspace_basis(A, n)
    B = subspace_basis(B, n)
    if A.shape[0] == 0 or B.shape[0] == 0:
        return np.zeros((0, n), dtype=float)
    # Intersection via stacking: find c such that c_A @ A = c_B @ B
    # i.e., [A; -B]^T c = 0
    nA, nB = A.shape[0], B.shape[0]
    # Build system: we want vectors v in row(A) ∩ row(B)
    # v = x @ A = y @ B => x @ A - y @ B = 0
    # Stack coefficients: [x, -y] @ [A; B] ... no.
    # Better: v in row(A) means v = x@A for some x.
    # v in row(B) means B @ v^T has full rank... no.
    # Standard method: intersection = kernel of the map from A+B to (A+B)/A + (A+B)/B
    # Practical: v in row(A) ∩ row(B) iff v in row(A) and v in row(B).
    # Use: row(A) ∩ row(B) = {x@A : x@A in row(B)}
    # Project each row of A onto row(B) and check.
    # Better approach: use the formula dim(A∩B) = dim(A) + dim(B) - dim(A+B)
    # and find the actual vectors via null space.

    # Method: stack [A^T | -B^T] and find null space.
    # If [A^T, -B^T] @ [x; y] = 0, then A^T x = B^T y, meaning x^T A = y^T B.
    # The intersection vectors are {x^T A : [x;y] in null([A; -B]^T)... }
    # Actually: we want v such that v in row(A) and v in row(B).
    # Equivalently: v = a@A and v = b@B for some a, b.
    # So a@A - b@B = 0, i.e., [a, -b] @ [A; B] = 0 (as a row vector times stacked matrix = 0 row).
    # Wait: [A; B] has shape (nA+nB, n). We want row vectors [a, -b] of length nA+nB
    # such that [a, -b] @ [A; B] = 0, i.e., a@A - b@B = 0.
    # This is the left null space of [A; B]... no, it's the null space of [A; -B] viewed as rows.
    # Let M = vstack([A, -B]), shape (nA+nB, n).
    # We want c (length nA+nB) such that c @ M = 0.
    # That's the left null space of M, or equivalently null(M^T).

    M = np.vstack([A, -B])  # (nA+nB, n)
    # null(M^T): M^T has shape (n, nA+nB). Find vectors c with M^T @ c = 0.
    # Use SVD of M^T:
    U, S, Vt = np.linalg.svd(M.T, full_matrices=True)  # M^T = U @ diag(S) @ Vt
    rank = int(np.sum(S > 1e-10))
    # Null space of M^T is spanned by rows of Vt[rank:] (these are the right singular vectors)
    null_vecs = Vt[rank:]  # shape (null_dim, nA+nB)

    if null_vecs.shape[0] == 0:
        return np.zeros((0, n), dtype=float)

    # For each null vector c, the intersection element is c[:nA] @ A
    intersection = null_vecs[:, :nA] @ A
    return subspace_basis(intersection, n)


def sum_subspaces(A, B, n):
    """Basis for the sum of row-spaces of A and B."""
    A = subspace_basis(A, n)
    B = subspace_basis(B, n)
    if A.shape[0] == 0:
        return B
    if B.shape[0] == 0:
        return A
    return subspace_basis(np.vstack([A, B]), n)


def dim_subspace(A, n):
    """Dimension of row-space of A."""
    return subspace_basis(A, n).shape[0]


# ─────────────────────────────────────────────────────────────────────────────
# Klyachko filtration
# ─────────────────────────────────────────────────────────────────────────────

class KlyachkoFiltration:
    """Decreasing filtration {E^rho(i)}_{i in Z} for a single ray rho.

    Parameters
    ----------
    ambient_dim : int
        Dimension r of the fiber V.
    levels : dict[int, array-like]
        Mapping i -> basis vectors for E^rho(i).
        For i <= min(keys), E^rho(i) = V.
        For i > max(keys), E^rho(i) = 0.
        Between keys, the filtration is constant at the value of the largest key <= i.
    """

    def __init__(self, ambient_dim, levels):
        self.n = ambient_dim
        self.levels = {}
        for i, vecs in levels.items():
            if isinstance(vecs, (list, tuple)):
                vecs = np.array(vecs, dtype=float) if len(vecs) > 0 else np.zeros((0, ambient_dim), dtype=float)
            if vecs.ndim == 1:
                vecs = vecs.reshape(1, -1) if vecs.shape[0] > 0 else np.zeros((0, ambient_dim), dtype=float)
            self.levels[i] = vecs
        self._keys = sorted(self.levels.keys())

    def at(self, i):
        """Basis matrix for E^rho(i)."""
        if not self._keys:
            return np.eye(self.n)
        if i <= self._keys[0]:
            return np.eye(self.n)
        if i > self._keys[-1]:
            return np.zeros((0, self.n), dtype=float)
        # Find largest key <= i
        best = self._keys[0]
        for k in self._keys:
            if k <= i:
                best = k
            else:
                break
        return self.levels[best]

    def support(self):
        """Range of i where filtration might jump (nontrivial graded pieces)."""
        if not self._keys:
            return range(0, 1)
        return range(self._keys[0], self._keys[-1] + 2)

    def graded_dim(self, i):
        """dim gr^rho(i) = dim E^rho(i) - dim E^rho(i+1)."""
        return dim_subspace(self.at(i), self.n) - dim_subspace(self.at(i + 1), self.n)


# ─────────────────────────────────────────────────────────────────────────────
# Multiplicity computation
# ─────────────────────────────────────────────────────────────────────────────

def compute_multiplicity(filt1, filt2, i, j):
    """Compute m_sigma(i,j) for cone sigma = <rho1, rho2>.

    m_sigma(i,j) = dim [ (E^rho1(i) ∩ E^rho2(j))
                       / ( (E^rho1(i+1) ∩ E^rho2(j)) + (E^rho1(i) ∩ E^rho2(j+1)) ) ]
    """
    n = filt1.n
    num = intersect_subspaces(filt1.at(i), filt2.at(j), n)
    d1 = intersect_subspaces(filt1.at(i + 1), filt2.at(j), n)
    d2 = intersect_subspaces(filt1.at(i), filt2.at(j + 1), n)
    den = sum_subspaces(d1, d2, n)
    return max(0, dim_subspace(num, n) - dim_subspace(den, n))


# ─────────────────────────────────────────────────────────────────────────────
# Chow ring element (truncated polynomial in generators, degree <= 2)
# ─────────────────────────────────────────────────────────────────────────────

class ChowRing:
    """Chow ring A*(X) for a toric surface.

    Generators: named classes (e.g., H1, H2 for P^1 x P^1).
    Relations: specified as which degree-2 monomials vanish.

    Elements are stored as:
      - deg0: rational scalar
      - deg1: dict {generator_name: coefficient}
      - deg2: dict {(gen_i, gen_j): coefficient} with i <= j lexicographically
    """

    def __init__(self, generators, relations_vanish=None):
        """
        generators: list of generator names for A^1(X)
        relations_vanish: set of (i,j) pairs (indices into generators) where
                          gen_i * gen_j = 0 in A^2(X).
        """
        self.generators = list(generators)
        self.gen_index = {g: i for i, g in enumerate(generators)}
        self.n_gen = len(generators)
        self.relations_vanish = relations_vanish or set()

    def zero(self):
        return ChowElement2(self)

    def one(self):
        e = ChowElement2(self)
        e.deg0 = Fraction(1)
        return e

    def generator(self, name):
        """Return the element corresponding to a single generator."""
        e = ChowElement2(self)
        e.deg1[self.gen_index[name]] = Fraction(1)
        return e


class ChowElement2:
    """Element of a ChowRing, truncated at degree 2."""

    def __init__(self, ring):
        self.ring = ring
        self.deg0 = Fraction(0)
        self.deg1 = [Fraction(0)] * ring.n_gen
        # deg2[i,j] for i <= j
        self.deg2 = {}  # (i,j) -> Fraction, i <= j

    def copy(self):
        e = ChowElement2(self.ring)
        e.deg0 = self.deg0
        e.deg1 = list(self.deg1)
        e.deg2 = dict(self.deg2)
        return e

    def _get_deg2(self, i, j):
        key = (min(i, j), max(i, j))
        return self.deg2.get(key, Fraction(0))

    def _set_deg2(self, i, j, val):
        key = (min(i, j), max(i, j))
        if key in self.ring.relations_vanish:
            return  # this product is zero
        if val == 0:
            self.deg2.pop(key, None)
        else:
            self.deg2[key] = val

    def _add_deg2(self, i, j, val):
        if val == 0:
            return
        key = (min(i, j), max(i, j))
        if key in self.ring.relations_vanish:
            return
        self.deg2[key] = self.deg2.get(key, Fraction(0)) + val
        if self.deg2[key] == 0:
            del self.deg2[key]

    def multiply(self, other):
        """Return self * other (new element)."""
        r = ChowElement2(self.ring)
        n = self.ring.n_gen

        # deg0 * deg0
        r.deg0 = self.deg0 * other.deg0

        # deg0 * deg1 + deg1 * deg0
        for i in range(n):
            r.deg1[i] = self.deg0 * other.deg1[i] + self.deg1[i] * other.deg0

        # deg0 * deg2 + deg2 * deg0
        for key, val in self.deg2.items():
            r._add_deg2(key[0], key[1], other.deg0 * val)
        for key, val in other.deg2.items():
            r._add_deg2(key[0], key[1], self.deg0 * val)

        # deg1 * deg1
        for i in range(n):
            if self.deg1[i] == 0:
                continue
            for j in range(n):
                if other.deg1[j] == 0:
                    continue
                r._add_deg2(i, j, self.deg1[i] * other.deg1[j])

        return r

    def power(self, n):
        """Compute self^n using (1+eps)^n = 1 + n*eps + n(n-1)/2*eps^2 (exact for surfaces)."""
        if n == 0:
            return self.ring.one()
        if n == 1:
            return self.copy()

        a0 = self.deg0
        if a0 == 0:
            raise ValueError("Cannot raise element with deg0=0 to a power.")

        ngen = self.ring.n_gen
        # eps = self/a0 - 1, so eps has deg0=0
        eps1 = [self.deg1[i] / a0 for i in range(ngen)]
        eps2 = {k: v / a0 for k, v in self.deg2.items()}

        # (1+eps)^n = 1 + n*eps1 + (n*eps2 + n*(n-1)/2 * eps1^2)
        n_frac = Fraction(n)
        coeff2 = Fraction(n) * Fraction(n - 1) / Fraction(2)
        a0_n = Fraction(a0) ** n  # a0 should be 1 for our use case

        r = ChowElement2(self.ring)
        r.deg0 = a0_n
        for i in range(ngen):
            r.deg1[i] = a0_n * n_frac * eps1[i]

        # n * eps2
        for key, val in eps2.items():
            r._add_deg2(key[0], key[1], a0_n * n_frac * val)

        # n*(n-1)/2 * eps1 ⊗ eps1
        for i in range(ngen):
            if eps1[i] == 0:
                continue
            for j in range(ngen):
                if eps1[j] == 0:
                    continue
                r._add_deg2(i, j, a0_n * coeff2 * eps1[i] * eps1[j])

        return r

    def __repr__(self):
        terms = []
        if self.deg0 != 0:
            terms.append(str(self.deg0))
        for i, g in enumerate(self.ring.generators):
            if self.deg1[i] != 0:
                c = self.deg1[i]
                if c == 1:
                    terms.append(f"+ {g}")
                elif c == -1:
                    terms.append(f"- {g}")
                elif c > 0:
                    terms.append(f"+ {c}*{g}")
                else:
                    terms.append(f"- {-c}*{g}")
        for (i, j), val in sorted(self.deg2.items()):
            if val == 0:
                continue
            gi, gj = self.ring.generators[i], self.ring.generators[j]
            monomial = f"{gi}*{gj}" if i != j else f"{gi}^2"
            if val == 1:
                terms.append(f"+ {monomial}")
            elif val == -1:
                terms.append(f"- {monomial}")
            elif val > 0:
                terms.append(f"+ {val}*{monomial}")
            else:
                terms.append(f"- {-val}*{monomial}")
        result = " ".join(terms) if terms else "0"
        if result.startswith("+ "):
            result = result[2:]
        return result


# ─────────────────────────────────────────────────────────────────────────────
# Main: Chern class from Klyachko data
# ─────────────────────────────────────────────────────────────────────────────

def compute_chern_class(rank, rays, cones, filtrations, chow_ring, ray_to_class):
    """Compute the total Chern class c(E) from Klyachko filtration data.

    Parameters
    ----------
    rank : int
        Rank of the vector bundle.
    rays : list of str
        Labels for the rays.
    cones : list of (int, int)
        Maximal cones as pairs of ray indices.
    filtrations : dict[int, KlyachkoFiltration]
        Filtration for each ray.
    chow_ring : ChowRing
        The Chow ring of X.
    ray_to_class : dict[int, list of (Fraction, int)]
        For each ray index, its divisor class as a linear combination of generators:
        list of (coefficient, generator_index) pairs.
        E.g., ray 0 -> [(1, 0)] means D_rho0 = 1 * gen_0.

    Returns
    -------
    ChowElement2 : the total Chern class
    dict : nonzero multiplicities and graded dimensions
    """
    result = chow_ring.one()
    data = {}

    # First product: over maximal cones
    for cone_idx, (r1, r2) in enumerate(cones):
        filt1 = filtrations[r1]
        filt2 = filtrations[r2]
        support1 = filt1.support()
        support2 = filt2.support()

        for i in support1:
            for j in support2:
                m = compute_multiplicity(filt1, filt2, i, j)
                if m == 0:
                    continue
                data[('cone', cone_idx, i, j)] = m

                # Build (1 + i*D_rho1 + j*D_rho2) in the Chow ring
                factor = chow_ring.one()
                for coeff, gen_idx in ray_to_class[r1]:
                    factor.deg1[gen_idx] += Fraction(i) * coeff
                for coeff, gen_idx in ray_to_class[r2]:
                    factor.deg1[gen_idx] += Fraction(j) * coeff

                factor_pow = factor.power(m)
                result = result.multiply(factor_pow)

    # Second product: over rays (negative exponent)
    for ray_idx in range(len(rays)):
        filt = filtrations[ray_idx]
        support = filt.support()

        for i in support:
            gr = filt.graded_dim(i)
            if gr == 0:
                continue
            data[('gr', ray_idx, i)] = gr

            # Build (1 + i*D_rho) in the Chow ring
            factor = chow_ring.one()
            for coeff, gen_idx in ray_to_class[ray_idx]:
                factor.deg1[gen_idx] += Fraction(i) * coeff

            factor_pow = factor.power(-gr)
            result = result.multiply(factor_pow)

    return result, data


# ─────────────────────────────────────────────────────────────────────────────
# Example: E = O(1,-3) ⊕ O(0,3) on P^1 × P^1
# ─────────────────────────────────────────────────────────────────────────────

def example_P1xP1():
    """Verify on E = O(1,-3) ⊕ O(0,3) on P^1 × P^1."""
    print("=" * 70)
    print("Example: E = O(1,-3) ⊕ O(0,3) on P^1 × P^1")
    print("Expected: c(E) = 1 + H1 + 3*H1*H2")
    print("=" * 70)

    # Chow ring: Z[H1, H2] / (H1^2, H2^2)
    ring = ChowRing(["H1", "H2"], relations_vanish={(0, 0), (1, 1)})

    # Rays and their divisor classes
    # ρ1+, ρ1- -> H1;  ρ2+, ρ2- -> H2
    rays = ["ρ1+", "ρ1-", "ρ2+", "ρ2-"]
    ray_to_class = {
        0: [(Fraction(1), 0)],  # D_ρ1+ = H1
        1: [(Fraction(1), 0)],  # D_ρ1- = H1
        2: [(Fraction(1), 1)],  # D_ρ2+ = H2
        3: [(Fraction(1), 1)],  # D_ρ2- = H2
    }

    # Maximal cones
    cones = [(0, 2), (0, 3), (1, 2), (1, 3)]

    # Klyachko filtrations for E = O(1,-3) ⊕ O(0,3)
    # Convention: for O(sum_rho m_rho D_rho), E^rho(i) = span{e_k : m_k(rho) >= i}.
    # For the canonical T-linearization on P^1 x P^1:
    #   O(a,b) has m_{rho1+}=a, m_{rho1-}=0, m_{rho2+}=b, m_{rho2-}=0.
    # So for O(1,-3) ⊕ O(0,3):
    #   rho1+: chars (1, 0), rho1-: chars (0, 0), rho2+: chars (-3, 3), rho2-: chars (0, 0)
    e1 = [1.0, 0.0]
    e2 = [0.0, 1.0]

    # ρ1+: E(i) = V for i<=0, span(e1) for i=1, 0 for i>=2
    filt_rho1p = KlyachkoFiltration(2, {
        0: np.eye(2),
        1: np.array([e1]),
        2: np.zeros((0, 2))
    })

    # ρ1-: E(i) = V for i<=0, 0 for i>=1
    filt_rho1m = KlyachkoFiltration(2, {
        0: np.eye(2),
        1: np.zeros((0, 2))
    })

    # ρ2+: E(i) = V for i<=-3, span(e2) for -2<=i<=3, 0 for i>=4
    filt_rho2p = KlyachkoFiltration(2, {
        -3: np.eye(2),
        -2: np.array([e2]),
        4: np.zeros((0, 2))
    })

    # ρ2-: E(i) = V for i<=0, 0 for i>=1
    filt_rho2m = KlyachkoFiltration(2, {
        0: np.eye(2),
        1: np.zeros((0, 2))
    })

    filtrations = {0: filt_rho1p, 1: filt_rho1m, 2: filt_rho2p, 3: filt_rho2m}

    chern, data = compute_chern_class(2, rays, cones, filtrations, ring, ray_to_class)

    print("\nNonzero multiplicities and graded dimensions:")
    for key, val in sorted(data.items()):
        if key[0] == 'cone':
            _, cidx, i, j = key
            r1, r2 = cones[cidx]
            print(f"  σ=<{rays[r1]},{rays[r2]}>, (i,j)=({i},{j}): m = {val}")
        else:
            _, ridx, i = key
            print(f"  dim gr^{rays[ridx]}({i}) = {val}")

    print(f"\nc(E) = {chern}")
    return chern, data


if __name__ == "__main__":
    example_P1xP1()

    # Quick line bundle verification
    print("\n" + "=" * 70)
    print("Line bundle tests: O(a,b) on P^1 × P^1")
    print("=" * 70)
    ring = ChowRing(["H1", "H2"], relations_vanish={(0, 0), (1, 1)})
    rays = ["ρ1+", "ρ1-", "ρ2+", "ρ2-"]
    ray_to_class = {
        0: [(Fraction(1), 0)], 1: [(Fraction(1), 0)],
        2: [(Fraction(1), 1)], 3: [(Fraction(1), 1)],
    }
    cones = [(0, 2), (0, 3), (1, 2), (1, 3)]

    def make_line_filt(m):
        return KlyachkoFiltration(1, {m: np.array([[1.0]]), m + 1: np.zeros((0, 1))})

    for a, b in [(1, 0), (0, 1), (2, 3), (1, -3), (-1, 2)]:
        filt = {0: make_line_filt(a), 1: make_line_filt(0),
                2: make_line_filt(b), 3: make_line_filt(0)}
        c, _ = compute_chern_class(1, rays, cones, filt, ring, ray_to_class)
        print(f"  O({a},{b}): c = {c}")
