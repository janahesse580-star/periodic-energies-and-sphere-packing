"""Algebraic certificates and independent finite examples for two layer estimates."""
import sympy as s
from fractions import Fraction as F
from itertools import combinations
import mpmath as mp

if not __debug__:
    raise SystemExit("Enable assertions.")
t = s.Symbol("t", positive=True)
x = t/(1+t)
b = (1+x)/2
a = b-x/4
eta, delta = x/16, x*x/16
p = (1+x)/(1-x)
A = 1+(2*delta+delta**2)*(1-b+eta)
# Substitute x=t/(1+t) and prove nonnegativity by coefficients.
def positive(*tests):
    for test in tests:
        top, bot = s.fraction(s.cancel(test))
        for term in (top, bot):
            co = s.Poly(term, t).all_coeffs()
            assert min(co) >= 0 and max(co) > 0
        assert s.limit(test, t, s.oo) >= 0
    return len(tests)

loss = ((p+1)*(A-1)/2 - delta+delta**2/2)/(p+1)
first = positive(1-x/6-(1+x/4)/(2*a), 2*b-6*eta-1,
                 s.Rational(9, 8)-A, 1-3*A/4,
                 2*x**2/256-loss, 3*delta/16-loss-x**2/256,
                 100*(p+1)-18*(4*(p+1)+2),
                 18-(1+4/x)*(2+4/x)*x**2/2)
eta, delta = x/32, x**2/64
loss = eta*delta+(1+eta/2)*delta**2
second = positive(1-x/10-(1+x/8)/(1+x/4),
                  (1+x)*(1-x/4)/(1+x/4)-1-x/5,
                  2*(1+x)-8*eta-1, x*x/1024-loss,
                  delta/8-loss-x*x/8192, x*x/200-loss-x*x/8192,
                  50-(1+8/x)*(2+8/x)*x**2/2, 1-x/4-(1+x/4)/p)
print("positive rational inequalities on the full parameter interval", first, second)
d, l, h, z2, w2, wz = s.symbols('d l h z2 w2 wz')
target = h*h+(1+d)**2*(l-h*h) - ((1+d)**2*z2 + w2 - 2*(1+d)*wz)
base = (1+d)*(l-z2-w2+2*wz)+d*(w2-h*h)
assert s.expand(target-base-d*(1+d)*(l-h*h-z2)) == 0
print("marked change of variables passed")

# In one dimension the first-face moment is exactly the sum over consecutive gaps.
# For a layer with a fixed active interval, direct integration over observation
# position gives the inclusion-exclusion sum over consecutive gaps.
count = 0
for m in range(2, 8):
    for pts in combinations(range(9), m):
        if pts[0]:
            continue
        for power in (2, 3, 5, 9):
            U = sum(F(1, (j-i)**power) for i, j in combinations(pts, 2))
            D = sum(F(1, (j-i)**power) for i, j in zip(pts, pts[1:]))
            assert (power-1)*U <= (power+1)*D and D <= U
            count += 1
print("exact collinear checks", count)

# Determine the error ratio for a regular simplex by symmetry. Conditional on
# sharing a unit-variance common factor, the competing projections have
# correlation 1/2. No subtraction of probabilities close to one.
mp.mp.dps = 55
pi, exp, sqrt = mp.pi, mp.exp, mp.sqrt
def density(y):
    return exp(-y*y/2)/sqrt(2*pi)

def tail(y):
    return mp.erfc(y/sqrt(2))/2

def c(n, a):
    return 2*mp.quad(lambda z:exp(-z)*(1+2*z/a)**(-mp.mpf(n)/2), [0, 2, 12, mp.inf])-1

for n in (2, 4, 9, 20):
    vals = []
    for a in (n, 2*n, 3*n):
        z0 = sqrt(2*a)
        def integrand(y):
            q = tail(z0-y)
            return density(y) * (-mp.expm1(n*mp.log1p(-q)) if q != 1 else 1)
        err = mp.quad(integrand, [-mp.inf, 0, z0/2, z0, mp.inf])
        ratio = err/(n*tail(sqrt(a)))
        assert 1 >= ratio >= c(n, a) >= mp.mpf(1)/(2*n+4)
        vals.append(mp.nstr(ratio, 14))
    print("simplex n, P/U at a=n,2n,3n", n, *vals)

# For the vertices of the cross-polytope the top of all projections at e_1
# equals max(0, (max_{j>1}|G_j| - G_1)/2), including the opposite vertex.
# Even powers allow an independent two-dimensional integral by incomplete
# normal moments. Normalize using the exact Gaussian half moment.
def mom(u, k):
    m0 = 1-tail(u)
    m1 = u*m0+density(u)
    for a in range(2, k+1):
        m0, m1 = m1, u*m1+(a-1)*m0
    return m1
for n in (2, 3, 5, 8):
    for power in (2*n, 4*n):
        def fn(v):
            return mom(v, power)*2*(n-1)*density(v)*mp.erf(v/sqrt(2))**(n-2)
        numerator = mp.quad(fn, [0, 1, 4, mp.inf])/2**power
        denom = (2*(n-1)*mp.power(2, -power/2)+mp.power(2, -power))*mom(mp.mpf(0), power)
        rat = numerator/denom
        assert (power-n)/(power+n) <= rat <= 1
        print("cross-polytope n, s, F/E", n, power, mp.nstr(rat, 14))
print("PASS")
