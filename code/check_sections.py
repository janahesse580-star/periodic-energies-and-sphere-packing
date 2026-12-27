"""Exact checks of the layer constants. Python 3.10+, standard library only.
No optimization data about the true best packing densities are used.
"""
from fractions import Fraction as Q
from math import comb, factorial
import sys

def poly(co,x):
    y=Q(0)
    for c in reversed(co):y=y*x+c
    return y

def case(b,c,h):
    # n=2b, s=2(b+c), vertical exponent sigma=2h.
    # Two independently integrated formulas for C(sqrt(u)), 0<=u<=1.
    # 1. horizontal radius squared x, split at x=1-u.
    direct=[Q((-1)**j*comb(b,j)) for j in range(b+1)]
    for j in range(b):
        direct[j]+=Q(b*(-1)**j*comb(b-1,j),c+j)
    # 2. layer-cake integral of balls.
    layers=[Q((b+c)*(-1)**j*comb(b,j),c+j) for j in range(b+1)]
    assert direct==layers
    J=Q(1,comb(b+h-1,b))
    # Derivative of u**h*C, divided by (b+c)*u**(h-1)
    psi=[a*(h+j)/(b+c) for j,a in enumerate(layers)]
    assert poly(layers,Q(0))==Q(b+c,c)
    assert poly(layers,Q(1))==Q(1,comb(b+c-1,b))
    if c==h:
        assert poly(psi,Q(1))==0 and poly(layers,Q(1))==J
        return
    l=Q(h,h+b)
    r=Q(1)
    hard=l**h*(1-l)**b
    assert poly(psi,l)>0>poly(psi,r)
    for _ in range(48):
        m=(l+r)/2
        if poly(psi,m)>0:l=m
        else:r=m
    # On this bracket u**h increases and C decreases. The stationary
    # expression (b+c)/(c-h)*u**h*(1-u)**b is decreasing here.
    inf1=l**h*poly(layers,r)
    sup1=r**h*poly(layers,l)
    inf2=Q(b+c,c-h)*r**h*(1-r)**b
    sup2=Q(b+c,c-h)*l**h*(1-l)**b
    assert hard<min(inf1,inf2)<=max(inf1,inf2)<=min(sup1,sup2)<J
    assert max(sup1,sup2)<(1+Q(1,10**9))*min(inf1,inf2)

def beta(b,d,z):
    # n=2b, m=2d. z=D_n**(-1/b) here is an arbitrary test number.
    # Horizontal and vertical integrations in unit-ball variables.
    v=1-z
    p=b*v/(d*z)
    left=b*sum(Q((-1)**i*comb(d,i),b+i)*z**(b+i) for i in range(d+1))
    right=z**b*v**d+d*sum(Q((-1)**i*comb(b,i),d+i)*(1-v**(d+i))
                           for i in range(b+1))
    # Total ball volume divided by V_n*V_m is 1/choose(b+d,d).
    assert left==right
    assert 0<left*comb(b+d,d)<1
    if p>1:assert 1<right/(z**b*v**d)<p/(p-1)

def profits():
    # Interior stationary costs x,y and unspent fraction z.
    for q in (Q(3,2),Q(2),Q(10),Q(10**15)):
        for p in (Q(1001,1000),Q(3),Q(20),Q(10**12)):
            a=(1-1/p)/q
            b=1/p
            x,y,z=a/(1+a+b),b/(1+a+b),1/(1+a+b)
            assert x+y+z==1 and x==a*z and y==b*z
            assert x>0 and y>0 and z>0 and (a/x**2+1/z**2)*(b/y**2+1/z**2)>1/z**4

if __name__=='__main__':
    if sys.flags.optimize:raise RuntimeError("Assertions must be enabled")
    count=edge=cases=0
    for b in range(1,13):
        for c in range(1,13):
            for h in range(1,c+1):
                case(b,c,h)
                count+=int(c>h)
                edge+=int(c==h)
        for d in range(1,12):
            for z in [Q(1,4),Q(1,2),Q(9,10),Q(999,1000),Q(1,10**4)]:
                beta(b,d,z)
                cases+=1
    profits()
    print("Interior section brackets",count,"boundary cases",edge)
    print("Beta identities",cases,"two-cost stationary points",16)
    print("Exact rational checks passed")
