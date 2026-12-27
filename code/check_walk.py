"""Diagnostic identities for reversible displacements, the dual form and Gaussian variations."""
import itertools as it
from fractions import Fraction as Q
import sympy as s

if not __debug__:
    raise SystemExit("Enable assertions.")
# Check the entire family of kernels on a short list of multisets of marked edges.
count = 0
edges = [(0, 1, (1, 0)), (1, 2, (1, 1)), (0, 2, (0, -1)), (0, 2, (2, 1))]
for amounts in it.product(range(3), repeat=len(edges)):
    if not sum(amounts):
        continue
    P = s.zeros(3)
    L = [s.zeros(3), s.zeros(3)]
    G = s.zeros(2)
    for (i, j, pair), a in zip(edges, amounts):
        v = s.Matrix(pair)
        z = s.Rational(a, 6)/v.dot(v)
        P[i, j] += z
        P[j, i] += z
        G += 2*z*v*v.T/3
        for r in range(2):
            L[r][i, j] += z*v[r]
            L[r][j, i] -= z*v[r]
    ones = s.ones(3, 1)
    P += s.diag(*list(ones-P*ones))
    assert min(P) >= 0 and P == P.T and P*ones == ones
    D = s.Matrix.hstack(*(a*ones for a in L))
    # Recursively condition on the FIRST marked transition.
    mu = s.zeros(3, 2)
    square = s.zeros(2)
    rhs = s.zeros(2)
    change = G
    power = s.eye(3)
    for k in range(1, 10):
        C = s.Matrix.vstack(*(ones.T*x*mu/3 for x in L))
        square += G+C+C.T
        mu = D+P*mu
        rhs += change
        change -= 2*D.T*power*D/3
        power *= P
        diff = k*G-square
        assert square == rhs and diff == diff.T
        assert min(diff[0, 0], diff[1, 1], diff.det()) >= 0
        assert s.trace(diff) <= k*(k-1)*s.trace(D.T*D)/3
        count += 1
print("exact marked-transition covariance checks", count)

# Exact test for the normalization of all dual contributions of a single edge.
a, b, xi, eta, h, y, lam, rho, sig, u, v, p, n, r, c = s.symbols(
    'a b xi eta h y lam rho sig u v p n r c', positive=True)
# xi,eta = two signed drift contributions, u,v = matrix tests,
# c = common traceless test, a,b = scalar multipliers.
edge = (a+b)*(y-h)/2+(xi-eta)/2+(u+v)/2+c-lam*((rho+sig)/2+1)
vertex_i = a*(y-h)+xi+u-lam*rho+c-lam
vertex_j = b*(y-h)-eta+v-lam*sig+c-lam
assert s.expand(2*edge-vertex_i-vertex_j) == 0

# Gaussian Hessian at x=(r,0,0), a symbolic PSD covariance with an off-diagonal term.
x0, x1, x2, d, t = s.symbols('x0 x1 x2 d t')
f = s.log(x0*x0+x1*x1+x2*x2)/2
H = s.hessian(f, (x0, x1, x2)).subs({x0:r, x1:0, x2:0})
assert H == s.diag(-1, 1, 1)/r**2
B = s.Matrix([[1, t, 0], [t, t*t, 0], [0, 0, 1]])
F = s.eye(3)+d*B*H/p
assert s.simplify(F.det().diff(d).subs(d, 0)-s.trace(B*H)/p) == 0
# first derivative of the completed square, including the discarded finite-size term
deriv = -s.trace(B*H)/(2*n*p)+B[0, 0]/(2*r*r)
assert s.simplify(deriv - (B[0, 0]-s.trace(B)/(n*p))/(2*r*r)-B[0, 0]/(n*p*r*r)) == 0
print("edge, Hessian and linearized determinant identities passed")

# Rational integration of the upper envelope. Partition at every crossing,
# then check the averaged supporting inequality for every pair of cells.
for K in (3, 4):
    lam = Q(1, K)
    grid = [Q(j, K**4) for j in range(K**4+1)]
    for F in (lambda x: x**2, lambda x: Q((13*x)//1, 19), lambda x: x/(2+x)):
        vals = {x:F(x) for x in grid}
        intervals = []
        for z, v in vals.items():
            crossings = [(y, (y+z)/2-lam*(f-v)/(y-z)) for y, f in vals.items() if y != z]
            lo = max([Q(0)]+[b for y, b in crossings if y < z])
            hi = min([1-lam]+[b for y, b in crossings if y > z])
            if hi <= lo:
                continue
            slope = (z-(lo+hi)/2)/lam
            for y, f in vals.items():
                assert f-v <= (y-z)*slope+(y-z)**2/(2*lam)
            intervals.append((hi-lo, slope))
        def envelope(x):
            return max(v-(z-x)**2/(2*lam) for z, v in vals.items())
        assert sum(w for w, _ in intervals) == 1-lam
        assert sum(w*g for w, g in intervals) == envelope(1-lam)-envelope(0)
        print("envelope mesh denominator and active count", K**4, len(intervals))
print("PASS")
