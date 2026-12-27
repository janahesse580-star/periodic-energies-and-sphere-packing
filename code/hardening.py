"""Finite exact arithmetic checks of the hardening proof.

The matrices in the sampling test model only the linear/quadratic algebra.
No optimality or Euclidean realizability of the examples is assumed.
"""
import sys
from itertools import product
from fractions import Fraction as Q
from math import prod


def sampled(a, kernel):
    n = len(a)
    linear = quadratic = total = Q(0)
    for subset in product((0, 1), repeat=n):
        prob = prod(t if keep else 1-t for t, keep in zip(a, subset))
        total += prob
        linear += prob * sum(subset)
        quadratic += prob * sum(kernel[i][j]*subset[i]*subset[j]
                                for i,j in product(range(n),repeat=2) if i != j)
    assert total == 1 and linear == sum(a)
    energy = sum(kernel[i][j]*a[i]*a[j] for i,j in product(range(n),repeat=2))
    assert quadratic == energy - sum(t*t for t in a)
    return linear, quadratic


def end_points():
    count = 0
    for n in (2, 4, 8):
        for P in (2, 3, 4, 6, 12, 75):
            for m in (1, 3, 5):
                power = m*P
                for r in (Q(1),Q(101,100),Q(11,10),Q(7,4)):
                    # Product of capped section and tangential power on r>=1.
                    def K(t):
                        return max(Q(0),1-Q(power,n)*(t*t-1))**(n//2)
                    assert K(r)*r**power <= 1
                    for s in (Q(1),Q(1001,1000),Q(5,4)):
                        assert K(s*r)*s**power <= K(r)
                        count += 1
    return count


def optimizer():
    count = 0
    for p in (2,3,5,11,31,250):
        E = Q(7,3)
        # Powers of z_0/(1+E*z_0^P), Z, and the ratio in the lower bound.
        z0p = 1/((p-1)*E)
        lhs = z0p / (1+E*z0p)**p
        Zp = Q(p,p+1)**p * 2/((p+1)*E)
        assert lhs/Zp == (1-Q(1,p*p))**p * Q(p+1,2*(p-1))
        for exp_d, omega in product((Q(1),Q(87,50),Q(500)),
                                    (Q(0),Q(1,1000),Q(1),Q(12))):
            C = exp_d/p+omega
            hs = (p+1)*C/2
            gain_p = (1-C/(2*hs))**p/hs
            assert 1/gain_p == (1+Q(1,p))**(p+1) * (exp_d+p*omega)/2
            count += 1
    return count


if __name__ == '__main__':
    if sys.flags.optimize:
        raise RuntimeError("Assertions must be enabled")
    trials = 0
    for n in range(2,8):
        for h in (1,3,9,10**7):
            # A positive definite equicorrelation matrix with diagonal 1.
            K = [[Q(1) if i==j else Q(1,h+1) for i in range(n)] for j in range(n)]
            a = [1/sum(row) for row in K]
            S,R = sampled(a,K)
            assert R == S-sum(x*x for x in a)
            b = [Q(i+1,n) for i in range(n)]
            sampled(b,K)
            trials += 2
    print("All subsets, weight vectors", trials)
    print("Section majorants and dilation bounds", end_points())
    print("Optimized power ratios", optimizer())
    print("Exact hardening checks passed")
