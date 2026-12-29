"""Exact algebra checks for the compactness proof, using only the standard library.

Rational identities in the dimension are checked in Q(n). Signs on half-lines
use translated coefficient arrays. The coordinate computations test one
Weyl tensor in dimensions 9 and 12. The analytic arguments are in the paper.
"""

from fractions import Fraction as F
from itertools import product
from math import comb


def require(ok, description):
    if not ok:
        raise ArithmeticError(description)


# Polynomials have coefficients in ascending degree. No polynomial gcd is needed.
def trim(p):
    m = len(p)
    while m > 1 and p[m - 1] == 0:
        m -= 1
    return tuple(p[:m])


def add(p, q):
    v = [F(0)] * max(len(p), len(q))
    for a in (p, q):
        for i, x in enumerate(a):
            v[i] += x
    return trim(v)


def mul(p, q):
    v = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            v[i + j] += x * y
    return trim(v)


def shifted(p, t):
    return [
        sum(a * comb(i, j) * t ** (i - j) for i, a in enumerate(p) if i >= j)
        for j in range(len(p))
    ]


class Rat:
    """Rational function of n, represented by two polynomials over Q."""

    def __init__(self, a, b=(1,)):
        if isinstance(a, Rat):
            self.a, self.b = a.a, a.b
            return
        self.a = trim(tuple(map(F, a))) if isinstance(a, tuple) else (F(a),)
        self.b = trim(tuple(map(F, b)))
        require(self.b != (0,), "zero polynomial denominator")

    def __neg__(self):
        return Rat(tuple(-x for x in self.a), self.b)

    def __add__(self, other):
        v = Rat(other)
        return Rat(add(mul(self.a, v.b), mul(v.a, self.b)), mul(self.b, v.b))

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Rat(other))

    def __rsub__(self, other):
        return Rat(other) + (-self)

    def __mul__(self, other):
        v = Rat(other)
        return Rat(mul(self.a, v.a), mul(self.b, v.b))

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = Rat(other)
        return self * Rat(v.b, v.a)

    def __rtruediv__(self, other):
        return Rat(other) / self

    def __eq__(self, other):
        v = Rat(other)
        return mul(self.a, v.b) == mul(v.a, self.b)

    def at(self, x):
        return shifted(self.a, x)[0] / shifted(self.b, x)[0]

    def positive_from(self, start):
        """Sufficient sign certificate on the real half-line n >= start."""
        num, den = (shifted(p, start) for p in (self.a, self.b))
        return num[0] > 0 and min(num) >= 0 and den[0] > 0 and min(den) >= 0


def exponents():
    """Check the balance (14), the orders in (15) and (17), and the slope (20)."""
    n = Rat((0, 1))
    a, p, q = (n - 2) / 2, 2 * n / (n - 2), 2 * n / (n + 2)
    require(1 / p + 1 / q == 1 and n / q - a == 2, "dual scaling")
    require((n - 2) / 4 * (p / q - 1) == 1, "conformal weight")
    c = (n - 2) / (4 * (n - 1))
    require(
        (p - 1) * n * (n - 2) / 4 / (2 * (n + 1) + n * (n - 2) / 4) == n / (n + 4),
        "second harmonic coercivity factor",
    )
    b = (n - 2) * q - n
    d = n / q - (n - 2) * (q - 1)
    require(b == n * (n - 6) / (n + 2) and d == a - b, "tail and dual exponents")
    require(n / q - a * (q - 1) - 2 * (q - 1) == 2, "linear functional scaling")
    s = 4 / (n - 2 - b)
    k0 = s * (n - 2)
    require(s == 2 * (n + 2) / (3 * n - 2), "cutoff radius")
    require(k0 == 4 + s * b and k0 == 8 - 2 * s * d, "three-way balance")
    require(k0 - 6 == 2 * (n * n - 9 * n + 2) / (3 * n - 2), "transition polynomial")
    for f in (s, 1 - s, b, n - 6 - b, n - 2 - k0, k0 - 4):
        require(f.positive_from(7), "strict separation above dimension six")
    for f in (k0 - 6, b - 2, n - 8, n - 8 - (b - 2)):
        require(f.positive_from(9), "sixth order regime")
    require(
        (-d).positive_from(12) and all(d.at(i) > 0 for i in range(7, 12)),
        "no logarithmic exception in the dual integral",
    )
    require(n - 8 - (b - 2) == 2 * (n - 6) / (n + 2), "difference of moment denominators")
    require(d == (-n * n + 12 * n - 4) / (2 * (n + 2)), "dual integral exponent")
    require((n - 4) * q - n == n * (n - 10) / (n + 2), "residual integrability")
    for dim, k, r in [
        (7, F(90, 19), F(266, 185)),
        (8, F(60, 11), F(88, 63)),
        (9, F(154, 25), F(18, 13)),
    ]:
        require(k0.at(dim) == k, "small dimension cutoff")
        require(F(2 * dim) / (dim - 2 + min(6, k)) == r, "lower norm exponent")
        if dim < 9:
            require(k < min(6, dim - 2) and b.at(dim) < 2, "strict cutoff gain")
    for dim, saving, error in [(3, F(9, 5), 2), (4, F(4, 3), 2), (5, F(5, 7), 1)]:
        require(-b.at(dim) == saving and 0 < saving < error, "mass strict gain")
        require(
            ((n - 2) * (q - 1)).at(dim) < 2 and n.at(dim) - a.at(dim) > 2,
            "integrable singular source",
        )
    require(b.at(6) == 0 and 1 / q.at(6) > F(1, 2), "dimension-six logarithms")
    # v_6^(1/3) is treated as a formal positive variable y.
    y = n
    dual, pair, lower = 6 * y * y, 6 * y * y * y, 6 * y * y * y * y
    require(pair * pair / dual == lower, "Lorentz pairing")
    require(c.at(6) * pair / 72 / lower == c.at(6) / (72 * y), "Lorentz coefficient")

    # Use the radial moment recurrence derived by integration in Section 5.1.
    def moment(m, j):
        return (n + 2 * j) / (2 * m - n - 2 * j - 2)

    require(moment(n - 2, 1) == (n + 2) / (n - 8), "energy moment")
    require(moment(a * q, 0) == n / (b - 2), "lower norm moment")
    slope = 2 * (n + 4) / (n + 2) * moment(n - 2, 1) - 2 * (n + 4) / n * moment(a * q, 0)
    require(slope == 2 * (n + 4) * (1 / (n - 8) - 1 / (b - 2)), "Weyl slope")
    require((-slope).positive_from(9), "strict slope sign")
    # Equation (19). With x=-J*z/N, 4/27 - (x^2-x^3)=(x-2/3)^2*(x+1/3).
    x = n
    require(
        F(4, 27) - x * x + x * x * x == (x - F(2, 3)) * (x - F(2, 3)) * (x + F(1, 3)),
        "unique cubic maximum for nonnegative x",
    )
    print("PASS  scalar identities in Q(n), shifted sign certificates and endpoints")


def curvature(dim):
    """Check the Section 6 tensor componentwise, then evaluate contractions at two vectors."""
    ix = range(dim)
    pairs = list(product(ix, repeat=2))
    triples = list(product(ix, repeat=3))
    quads = list(product(ix, repeat=4))
    C = dict.fromkeys(quads, 0)
    for i, j, k in [(0, 1, 1), (2, 3, 1), (0, 2, -1), (1, 3, -1)]:
        C[i, j, i, j] = C[j, i, j, i] = k
        C[i, j, j, i] = C[j, i, i, j] = -k
    require(all(sum(C[i, j, i, l] for i in ix) == 0 for j, l in pairs), "trace of C")
    require(
        all(C[i, j, k, l] + C[i, k, l, j] + C[i, l, j, k] == 0 for i, j, k, l in quads),
        "first Bianchi identity",
    )
    # H_ij = C_ikjl x_k x_l. D_ijkl = partial_k partial_l H_ij.
    D = {(i, j, k, l): C[i, k, j, l] + C[i, l, j, k] for i, j, k, l in quads}
    for i, j in pairs:
        require(sum(D[i, j, k, k] for k in ix) == 0, "harmonic H")
        require(sum(D[k, k, i, j] for k in ix) == 0, "trace of H")
        require(sum(D[k, i, k, j] for k in ix) == 0, "divergence of H")

    def twice_linear_Riemann(B):
        return {
            (i, j, k, l): B[i, l, j, k] + B[j, k, i, l] - B[i, k, j, l] - B[j, l, i, k]
            for i, j, k, l in quads
        }

    R2 = twice_linear_Riemann(D)
    require(all(R2[key] == -6 * C[key] for key in quads), "nonzero Weyl jet")
    sum_D4 = dict.fromkeys(quads, 0)
    z_sum = 0
    for axis in ix:
        # Differentiate |x|^2 H at x=e_axis.
        for i, j, k, l in quads:
            sum_D4[i, j, k, l] += (
                2 * (k == l) * C[i, axis, j, axis]
                + 2 * (k == axis) * D[i, j, l, axis]
                + 2 * (l == axis) * D[i, j, k, axis]
                + D[i, j, k, l]
            )
        z_sum += sum(D[i, j, k, axis] ** 2 for i, j, k in triples)
    require(
        all(sum_D4[key] == (dim + 4) * D[key] for key in quads),
        "angular second moment for quartic jet",
    )
    require(12 * z_sum == sum(x * x for x in R2.values()), "averaged scalar coefficient")
    # The remaining contractions are evaluated only at these two vectors.
    for point in [tuple(range(1, dim + 1)), tuple((-1) ** i * (i + 1) for i in ix)]:
        H = {
            (i, j): sum(C[i, k, j, l] * point[k] * point[l] for k, l in pairs) for i, j in pairs
        }
        require(all(sum(H[i, j] * point[j] for j in ix) == 0 for i in ix), "radial gauge")
        dH = {(i, j, k): sum(D[i, j, k, l] * point[l] for l in ix) for i, j, k in triples}
        G2 = {(k, i, j): dH[k, j, i] + dH[k, i, j] - dH[i, j, k] for i, j, k in triples}
        X = sum(dH[i, l, j] * dH[j, l, i] for i, j, l in triples)
        Z = sum(v * v for v in dH.values())
        mid = sum(dH[i, j, k] * G2[k, i, j] for i, j, k in triples)
        last = sum(G2[k, j, l] * G2[l, j, k] for j, k, l in triples)
        require(
            mid == 2 * X - Z and last == 2 * X - Z and -2 * X + 2 * mid - last == -Z,
            "unit determinant curvature contractions",
        )
        r2 = sum(x * x for x in point)
        cross = sum(
            dH[i, j, k] * (r2 * dH[i, j, k] + 2 * point[k] * H[i, j]) for i, j, k in triples
        )
        require(cross == r2 * Z + 4 * sum(v * v for v in H.values()), "radial cross term")
    print("PASS  coordinate Weyl jet and quadratic contractions in dimension", dim)


def stability_tail():
    """Radial profile, energy and scaling in Section 10, in Q(n)."""
    n = Rat((0, 1))
    a = (n - 2) / 2
    # Set R=1 and factor out the area of the unit sphere. Use homogeneity
    # to recover arbitrary R. Match the interior/exterior values and slopes.
    c0, c2 = -n / 2, (n - 2) / 2
    require(c0 + c2 == -1 and 2 * c2 == n - 2, "C1 matching at R")
    lap = 2 * n * c2
    mass = F(1, 2) + c0 / n + c2 / (n + 2)
    require(mass == (n - 2) / (2 * (n + 2)), "outer L1 mass")
    # Kappa times unit sphere area, at the optimizing unit radius.
    cost_multiplier = lap / mass
    require(cost_multiplier == 2 * n * (n + 2), "radial matching equation")
    interior = 4 * c2 * c2 / (n + 2)
    exterior = (n - 2) * (n - 2) / (n - 2)
    energy = interior + exterior + cost_multiplier * mass * mass
    require(energy == n * (n - 2) / 2, "optimal exterior cost")
    require(2 * a + 4 == n + 2 and n - a == a + 2, "projection scale")
    # rho = gamma^(-1/(n+2)), lambda = rho^j. Compare bubble and tail.
    j = (n - 2) / (n - 6)
    require(2 * a * (j - 1) == 4 * j, "tail energy exponent")
    require((j - 1).positive_from(7), "separation of the two radii")
    require(1 - 4 / (n - 2) == 1 / j, "lower bound on projection")
    require((4 * j / (n + 2)).at(7) == F(20, 9), "dimension-seven gap")
    require((2 * a / (n + 2)).at(6) == F(1, 2), "dimension-six logarithmic rate")
    require((1 / a.at(6)) / 2 == F(1, 4), "dimension-six half annulus")
    # Scalar maximum of A L^4 - K L^(n-2), divided by A L^4 there.
    require(1 - 4 / (n - 2) == (n - 6) / (n - 2), "reduced maximum")
    require(4 * j / (n + 2) == 4 * (n - 2) / ((n + 2) * (n - 6)), "gap exponent")
    # Under g -> f g, xi scales as f^(-(n+2)/4).
    xi_weight = -(n - 2) * (2 * n / (n - 2) - 1) / 4
    cost_weight = 2 * xi_weight * (n - 2) / (n + 2)
    require(cost_weight == -(n - 2) / 2, "conformal covariance of K")
    require(cost_weight + (n - 2) / 2 == 0, "scaling of the optimized tail")
    require(cost_weight.at(6) == -2, "conformal invariance of K/A at six")
    print("PASS  radial minimizer, two radii and large-exponent constants")


if __name__ == "__main__":
    exponents()
    stability_tail()
    curvature(9)
    curvature(12)
    print("Exact arithmetic checks only. The analytic arguments are in the paper.")
