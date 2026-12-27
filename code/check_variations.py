"""Exact finite consistency checks for the marked variational argument.
Python 3.10+, standard library. Finite tests do not certify compactness,
asymptotic independence, or passage to a limiting edge law.
"""
from fractions import Fraction as F
from itertools import product
import sys

def avg(xs):
    xs=tuple(xs)
    return sum(xs,F(0))/len(xs)

def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))

def norm(x):
    return tuple(a/sum(x) for a in x)

def square(x):return tuple(v*v for v in x)

def var(w,x):
    return dot(w,square(x))-dot(w,x)**2

def times(x,y):
    return tuple(sum(x[j]*y[k-j] for j in range(k+1)) for k in range(3))

def power(x,a):
    # Truncated binomial expansion at a constant term of one.
    assert x[0]==1
    return (F(1),a*x[1],a*x[2]+a*(a-1)*x[1]**2/2)

def test(p,beta,m,shift):
    # The same differentiation rules hold for an arbitrary finite
    # probability space of v. Integer exponents make the base weights rational.
    z=range(m)
    f=tuple(F(3+i,1+i%2) for i in z)
    b=tuple(F((i+shift)**2%7-3,2+i%3) for i in z)
    rr=[norm([F(2)**(j*i)/a**beta for i,a in zip(z,f)]) for j in range(-3,4)]
    q=tuple(avg(s) for s in zip(*rr))
    beta_var=beta*avg(var(w,b) for w in rr)
    # Perturb f in affine coordinates, and then separately perturb log f.
    for logarithmic in (False,True):
        numerator=(F(1),F(0),F(0))
        for w in rr:
            parts=[power((F(1),x,x*x/2 if logarithmic else F(0)),-beta) for x in b]
            tmp=tuple(dot(w,col) for col in zip(*parts))
            numerator=times(numerator,power(tmp,-p/(beta*len(rr))))
        assert numerator[1]==p*dot(q,b)
        h=p*dot(q,b)**2-beta_var
        if not logarithmic:h-=dot(q,square(b))
        assert 2*numerator[2]==p*h
        if not logarithmic:assert h<0
    # In the gradient identity the conditioning on i changes the law of v.
    adj=tuple(avg(w[i]*(dot(w,b)-b[i]) for w in rr)/q[i] for i in z)
    assert dot(q,adj)==0
    assert dot(q,square(adj))<=beta_var/beta
    # Direct variation of q_i(x) from the normalized numerator ratios.
    for i in z:
        derivative=avg(beta*w[i]*(dot(w,b)-b[i]) for w in rr)
        assert derivative==beta*q[i]*adj[i]

def rows(m):
    # The summation inequality after changing the origin of an edge,
    # keeping its endpoint fixed. Test on a finite cyclic group.
    f=[F(1+(i*i+2*i)%7,2) for i in range(m)]
    def kernel(i,u):
        u%=m
        return F(1,1+min(u,m-u)**2+i%4)
    k=[sum(kernel(i,j-i)*f[j] for j in range(m)) for i in range(m)]
    count=0
    for i,h in product(range(m),repeat=2):
        terms=[kernel(i,j-i)*f[j]/k[i] * kernel(h,j-h)*k[i]/(kernel(i,j-i)*k[h])
               for j in range(m)]
        assert sum(terms)==1
        assert sum(terms[::2])<1
        count+=1
    return count

def slopes():
    # Strict threshold after the cap estimate. No decimal tolerances.
    count=0
    for k in (F(1,10**16),F(1,100),F(1,3),F(1),F(3),F(10**16)):
        a=2+1/k
        for e in (F(1,10**20),F(1,10000),F(1,5),F(1),F(4)):
            t=1+e
            assert a*(t-F(1,2))/t-1-1/(2*k)==a*e/(2*t)>0
            assert t-t*t/2==F(1,2)-e*e/2
            y=min(F(1,16),(a-2)/(4*a))
            assert (a-2)*y/(1+y)>a*y*y
            count+=1
    assert F(4,32)+F(1,16)-F(1,2)<0
    assert F(2,32)+F(2,16)-F(1,2)<0
    assert 2+F(1,3)<3
    return count

if __name__=='__main__':
    if sys.flags.optimize:raise RuntimeError("Assertions must be enabled")
    cases=0
    for p,b,m,j in product([F(1,100),F(1,2),F(99,100)],[1,3,11],[3,5,9],range(4)):
        test(p,b,m,j)
        cases+=1
    print("Affine and logarithmic perturbations",2*cases)
    print("Row changes",sum(rows(m) for m in (3,7,12)))
    print("Strict threshold checks",slopes())
    print("Exact rational checks passed")
