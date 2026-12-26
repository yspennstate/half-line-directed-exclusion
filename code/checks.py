"""Finite local checks using integers and rational arithmetic, separate from paths.cpp."""
from itertools import product,accumulate,combinations
from fractions import Fraction as Q
def move(a,i,b):
    a=list(a)
    if a[i]==b:
        for j in [i+1,i+2]:
            if j<len(a) and a[j]!=b:
                a[i],a[j]=a[j],a[i]
                break
    return tuple(a)
def join(a,b):return tuple(map(max,a,b))
def le(a,b):return join(a,b)==b
def h(a,d):return tuple(accumulate((d,)+a))
bits=lambda n:list(product((0,1),repeat=n))
count=0
for a,b,c in product(bits(3),bits(3),range(2)):
    x,y=move(a,0,c),move(b,0,c)
    assert le(join(x,y),move(join(a,b),0,c))
    if le(a,b):assert le(x,y)
    if a[:2]==(1,0) and b[:2]==(0,1) and c==1:assert sum(join(x,y))<sum(join(a,b))
    for d in range(5):
        if le(h(a,0),h(b,d)):
            assert le(h(x,0),h(y,d))
            count+=1
print(count,'ordered height comparisons')
def marks(a):
    return [move(a,i,c) for i in range(3) for c in range(2)]
def current(a,i):
    return sum(sum(a[:i+1])-sum(x[:i+1]) for x in marks(a))
for a,b in product(bits(5),repeat=2):
    z=join(a,b)
    loss=drift=0
    for x,y,w in zip(marks(a),marks(b),marks(z)):
        loss+=w[2]-max(x[2],y[2])
        drift+=max(0,x[2]-y[2])-max(0,a[2]-b[2])
    flux=lambda i:current(z,i)-current(b,i)
    assert loss>=0 and drift==flux(1)-flux(2)-loss
print('1024 local discrepancy identities')
assert sum(move(a,i,c)[0]*move(a,i,c)[1]-a[0]*a[1]
           for a,i,c in product(bits(4),range(2),range(2)))==-2
# Balance at individual sites in Q[sqrt(2)], storing constant and radical coefficients.
p=[(0,0),(0,1),(1,0)]
for _ in range(110):
    a,b=p[-1];p.append((2*b-a,a-b))
for j in range(1,101):
    for d in [0,1]:
        assert (1+(j>1)+(j>2))*p[j][d]==p[j-1][d]+p[j+1][d]+p[j+2][d]
print('100 stationary site balances and fair boundary drift')
F=lambda r:2*r*(1-r)*(2*r-1)
P=lambda z:z-8*z**3+Q(144,5)*z**5
for r,u in product([Q(i,32) for i in range(33)],repeat=2):
    z,w=r-Q(1,2),u-Q(1,2)
    det=(r-u)*(P(z)-P(w))-(F(r)-F(u))**2
    assert det==12*(z+w)**2*(z-w)**4+Q(4,5)*(z-w)**6 and (det>0)==(r!=u)
    assert F(r)==4*r*(1-r)*(r-Q(1,2))
print('1089 entropy determinants and secants')
# Include two empty sites after the last possible initial particle.
def V(a):return sum(Q(2**j,64**i) for i,j in enumerate(k for k,b in enumerate(a,1) if b))
for a in bits(12):
    a=a+(0,0)
    v=V(a)
    d=sum(V(move(a,i,a[i]))-v for i in range(12))
    assert d<=10-v/10
print('4096 finite-sector drift checks')
