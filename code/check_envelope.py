"""Exact checks on the block comparison, endpoint test and colour bounds.

Uses rational arithmetic. The finite substitutions below test algebra and
Taylor bounds. They do not test compactness or the passage to an optimizer.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import factorial
import sys


def exp_minus(x):
    assert 0 <= x <= 2
    sums = [sum(((-x)**i / factorial(i) for i in range(j+1)), Q(0))
            for j in (35, 34)]
    return sums


def atan_bounds(x):
    s = sum(((-1)**i * x**(2*i+1)/(2*i+1) for i in range(40)), Q(0))
    return s, s+x**81/81


def constants():
    g, c, slack = Q(11,40), Q(153,1000), Q(5,1000)
    lower_pi = 16*atan_bounds(Q(1,5))[0] - 4*atan_bounds(Q(1,239))[1]
    assert 2/exp_minus(1-2*g)[0] < lower_pi
    assert exp_minus(1-2*c)[1] < Q(1,2)
    for l in (2,3):
        w, e = Q(1,l), Q(l-1,l)
        h = (g+c)/l
        y = h+g
        margin = exp_minus(2*(g+slack))[0] - w - e*exp_minus(2*y/e)[1]
        assert margin > Q(49,100000)
        assert y/2000 < slack and e/4000 < slack
        print("Blocks", l, "lower bound on exponential gap in 1e-12 units",
              margin*10**12//1)


def substitutions():
    count = 0
    # Use z=exp(-2x) and check the individual log arguments exactly.
    for l, theta, z in product((2,3,4,7,100),
                               (Q(0),Q(1,100000),Q(1,3),Q(1,2),Q(1)),
                               (Q(1,10**40),Q(1,5),Q(1,2),1-Q(1,10**16))):
        w, e = Q(1,l), Q(l-1,l)
        D = w+theta*e+e*(1-theta)*z
        b = e*(1-z)/(2*D)
        assert 0 < b < e/(2*(w+theta*e))
        assert 1+2*(1-theta)*b == 1/D
        assert 1-2*(w+theta*e)*b/e == z/D
        assert e*(1-z)/2 <= b
        slope = e-e*(1-theta)*z/D
        assert 0 < slope <= e
        if theta >= Q(1,2):
            assert b <= 1-z
        count += 1
    print("Exact change-of-coordinate tests", count)


def ties():
    count = 0
    # Verify the all-subsets identity on arbitrary simplex points.
    for l in range(2,6):
        for vector in product(range(1,4), repeat=l):
            a = [Q(t,sum(vector)) for t in vector]
            w = Q(1,l)
            for D in (Q(0),Q(1,5),Q(1),Q(10**8)):
                residual = [D*t-w for t in a]
                V = sum(map(abs,residual))
                for r in range(1,l):
                    for I in combinations(range(l),r):
                        s = sum(a[i] for i in I)
                        # Expand sum_j (1_{j in I} - s)(D a_j - w).
                        assert s-w*r == sum(residual[i] for i in I) - s*sum(residual)
                        assert abs(s-w*r) <= V
                        count += 1
    print("All-subset tests", count)


def colours():
    # Rational bounds valid for J >= 100. U1 and U2 solve U(U-P)=R.
    u1, u2 = Q(399,100), Q(444,100)
    assert u1*(u1-4) < -Q(1,100) and u2*(u2-4) < 2
    assert Q(992,1000)/(Q(992,1000)+Q(102,100)) > Q(49,100)
    assert (Q(51,100)*u1+Q(49,100)*u2)/4-1 > Q(5,100)
    assert Q(1,100)/u1**2 < Q(1,1000)
    assert Q(204,100)/16 < Q(128,1000)
    assert Q(1,200)*(Q(1128,990))**2 < Q(7,1000)
    r = Q(128,1000)
    assert r**2/(1-r**3) < Q(2,100)
    assert Q(49,100)-Q(7,1000) > Q(48,100)
    assert Q(102,100)**2/(u1**2*Q(4,5)) < Q(82,1000)
    assert 2*Q(102,100)**2/(u1**2-Q(1,100)) < Q(4,5)
    print("Two-colour uniform constant checks passed")


if __name__ == '__main__':
    if sys.flags.optimize:
        raise RuntimeError("Assertions must be enabled")
    constants()
    substitutions()
    ties()
    colours()
    print("Exact rational checks passed")
