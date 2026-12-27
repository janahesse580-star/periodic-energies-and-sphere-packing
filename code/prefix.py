"""Independent priority-thinning checks by enumeration of phase cells.
Conditional comparisons use the full initial configuration in each layer.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
from itertools import permutations,product
from math import prod

# Adjacent layers at 3/5 require a horizontal separation of 4/5.
# On the circle of length 5, compute no-blocking probabilities by exact
# midpoint quadrature on 25 intervals for each relative shift.
layers=((0,5),(2,9),(4,16))
V=[(i,x) for i,row in enumerate(layers) for x in row]


def earlier(u,v):
    d=(u-v)%50
    return min(d,50-d)<8


def survive(j,x,idx):
    possible=[[2*y for y in row if idx[i,y]<idx[j,x]] if abs(i-j)==1 else []
              for i,row in enumerate(layers)]
    def nohit(row,h):
        return not any(earlier(2*x,u+h) for u in row)
    count=prod(sum(nohit(row,h) for h in range(1,50,2)) for row in possible)
    def uncovered(row):
        a=sorted(row)
        if not a:
            return Q(1)
        return sum(max(0,t-s-16) for s,t in zip(a,a[1:]+[a[0]+50]))/Q(50)
    exact=prod(uncovered(row) for row in possible)
    assert Q(count,25**3)==exact
    return exact


def check(order):
    idx={v:i for i,v in enumerate(order)}
    prob={v:survive(*v,idx) for v in V}
    for z in set(prob.values()):
        prefix=[[u for u in row if prob[j,u]>=z] for j,row in enumerate(layers)]
        for j,row in enumerate(prefix):
            assert sorted(row,key=lambda u:idx[j,u])==sorted(layers[j],key=lambda u:idx[j,u])[:len(row)]
        cuts=sorted((max(idx[j,u] for u in row),j) for j,row in enumerate(prefix) if row)
        for h,(pos,j) in enumerate(cuts):
            assert all(idx[i,u]<pos for _,i in cuts[:h] for u in prefix[i])
    return sum(prob.values())


values=[check(order) for order in permutations(V)]
print('All',len(values),'orders, expected counts in [',min(values),',',max(values),']')
