from collections import defaultdict
from itertools import product

class ToricChernFormal:

    def __init__(self, rays, filtrations):
        """
        rays: list of ray names
        filtrations: dict
            filtrations[rho] = dict {i: dim_gr_i}
        """
        self.rays = rays
        self.filtrations = filtrations

    # ------------------------------------------------------------
    # Step 0: expand filtration into weight-multiplicity form
    # ------------------------------------------------------------
    def weights(self, rho):
        return self.filtrations[rho]

    # ------------------------------------------------------------
    # Step 1: cone filtration space (formal intersection model)
    # ------------------------------------------------------------
    def cone_spaces(self, sigma):
        """
        sigma = tuple of rays (rho1,...,rhok)

        We model:
        F_sigma(I) = ∩ E^{rho_j}(i_j)
        but since we don't know subspaces, we approximate
        dimension as product of graded multiplicities.
        """

        weight_lists = [list(self.filtrations[rho].items()) for rho in sigma]

        # all multi-indices
        all_I = list(product(*[[i for i,_ in wl] for wl in weight_lists]))

        F = {}

        for I in all_I:
            # multiplicative proxy for intersection dimension
            dim = 1
            for rho, i in zip(sigma, I):
                dim *= self.filtrations[rho][i]
            F[I] = dim

        return F

    # ------------------------------------------------------------
    # Step 2: Möbius-style extraction (formal inversion)
    # ------------------------------------------------------------
    def cone_multiplicities(self, F):
        """
        crude inversion on coordinatewise poset
        """

        keys = list(F.keys())
        G = {}

        def dominates(I1, I2):
            return all(a >= b for a,b in zip(I1, I2)) and I1 != I2

        for I in keys:
            val = F[I]
            correction = 0

            for J in keys:
                if dominates(J, I):
                    correction += G.get(J, 0)

            G[I] = val - correction

        return G

    # ------------------------------------------------------------
    # Step 3: build factor string
    # ------------------------------------------------------------
    def factor(self, sigma, I):
        expr = []
        for rho, i in zip(sigma, I):
            expr.append(f"{i}·D_{rho}")
        return "(1 + " + " + ".join(expr) + ")"

    # ------------------------------------------------------------
    # Step 4: full cone contribution
    # ------------------------------------------------------------
    def cone_factor_list(self, sigma):
        F = self.cone_spaces(sigma)
        G = self.cone_multiplicities(F)

        output = []

        for I, mult in G.items():
            if mult != 0:
                output.append((self.factor(sigma, I), mult))

        return output

    # ------------------------------------------------------------
    # Step 5: ray correction terms
    # ------------------------------------------------------------
    def ray_factors(self):
        out = []
        for rho in self.rays:
            for i, d in self.filtrations[rho].items():
                if d != 0:
                    out.append((f"(1 + {i}·D_{rho})", -d))
        return out

    # ------------------------------------------------------------
    # FINAL OUTPUT
    # ------------------------------------------------------------
    def compute(self, cones):
        result = []

        for sigma in cones:
            result += self.cone_factor_list(sigma)

        result += self.ray_factors()

        return result

    def print(self, factors):
        for f, e in factors:
            print(f"{f} ^ {e}")


rays = ["rho1", "rho2", "rho3", "rho4"]

filtrations = {
    "rho1": {0: 1, 1: 1},
    "rho2": {-1: 0, 0: 0},

    "rho3": {3: 1, -3: 1},
    "rho4": {3: 0, -3: 0},
}

cones = [
    ("rho1", "rho3"),
    ("rho1", "rho4"),
    ("rho2", "rho3"),
    ("rho2", "rho4"),
]


tc = ToricChernFormal(rays, filtrations)

factors = tc.compute(cones)
tc.print(factors)

