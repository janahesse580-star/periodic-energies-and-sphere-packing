"""Independent algebra checks for recursive Riesz columns."""
import sympy as S
from itertools import product
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError('Assertions must be enabled')

a,n,m=S.symbols('a n m',positive=True)
c=a+n
b=c+m
r=c/n
beta=b/m
theta=(r-1)/(r+1)
x=beta/(beta+r-1)
assert S.cancel(x*(1/a-1/b)-(1/a-1/c))==0
assert S.cancel((1-x)*(1/a-1/b)-(1/c-1/b))==0
assert S.cancel((beta+theta)/(theta*(1+beta))-(1+2*n*b/(a*(b+m))))==0
print('Both recursion coefficients and local logarithm exact')
# Integrate along every interval of the weighted truncated mass function.
def check(items,v,k):
    rho=sum(t*y for t,y in zip(items,v))
    if not rho:
        return 0
    vals=sorted(set([0]+list(items)))
    area=0
    for i,j in zip(vals,vals[1:]):
        alpha=sum((y*t for y,t in zip(v,items) if t>=j),Q(0))
        slope=sum((y for y,t in zip(v,items) if t>=j),Q(0))
        area+=alpha*(j**k-i**k)*(k+1)-slope*(j**(k+1)-i**(k+1))*k
    assert area==sum(y*t**(k+1) for y,t in zip(v,items))
    return 1

v=[Q(1,2),Q(7,4),Q(1,1000),Q(30)]
print('Weight moment checks',sum(check(row,v,k) for k in range(2,7)
      for row in product([0,Q(1,10000),Q(3,2),10,20000],repeat=4)))
