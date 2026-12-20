"""Independent upper certificate and fiber check for rank22.json.

This program needs only Python 3.10+ and the local verify_model and verify_upper
modules. For the proof of the algorithm see notes/upper.md and notes/rank22.md.
"""
import json
import sys
import verify_model as vm
import verify_upper as vu
from verify_upper import add,mul,scale,power,check,coprime

MODEL=vu.MODEL.with_name('rank22.json')
TESTS=[(647,28,310,11),(677,29,312,1),(683,29,312,1),(673,29,312,9)]

SMALL=[(113,28,310,11),(113,29,312,1),(137,29,312,1),(137,29,312,9)]

def quotient():
    data=json.loads(MODEL.read_text())
    check(data['ainvs'][:3]==['0']*3,'short form')
    N=[1,0,2,0,1]
    D=[0,-2,0,2]
    def rep(P,d):
        check(len(P)==4*d+1 and P[-1],'degree')
        powers=[[1]]
        for _ in range(d):
            powers.append(mul(powers[-1],N))
        V=[]
        w=[1]
        for i in range(d+1):
            t,r=divmod(P[i],(-2)**i)
            check(not r,'integer quotient')
            V.append(t)
            P=add(P,scale(mul(w,powers[d-i]),-t))
            w=mul(w,D)
        check(not any(P),'quotient identity')
        return V[::-1]
    return [rep(vm.poly(v),d) for v,d in zip(data['ainvs'][3:],(112,168),strict=True)]

MULTIPLE=[([-2,1],2),([2,1],2),([-4,1],4),([0,1],4),
          ([-512,512,-64,-64,24,-8,1],2),([-512,0,-64,320,-136,0,5],2)]

def factors(F,G):
    R=add(scale(power(F,3),4),scale(power(G,2),27))
    fac=[1]
    simple=[1]
    for v,e in MULTIPLE:
        simple=mul(simple,v)
        fac=mul(fac,power(v,e))
    Q=[0]*(len(R)-len(fac)+1)
    for j in reversed(range(len(Q))):
        q,rem=divmod(R[j+len(fac)-1],fac[-1])
        check(not rem,'exact division')
        Q[j]=q
        for k,r in enumerate(fac):
            R[j+k]-=q*r
    while Q and Q[-1]==0:
        Q.pop()
    check(not any(R) and len(Q)==298 and len(fac)==37,'discriminant factors')
    return simple,Q

def good(F,G,p):
    simple,Q=factors(F,G)
    check(vm.prime(p) and p>3 and F[-1]*G[-1]*Q[-1]*simple[-1]%p,'prime and degrees')
    check(coprime(F,G,p) and coprime(Q,simple,p),'collisions')
    deriv=lambda f:[j*v for j,v in enumerate(f)][1:]
    check(coprime(Q,deriv(Q),p) and coprime(simple,deriv(simple),p),'squarefreeness')

def twist(F,G,j):
    d=[[1],[0,-2,1],[0,2,1],[-4,0,1]][j]
    return mul(F,power(d,2)),mul(G,power(d,3))

def verify(verbose=False,tests=TESTS):
    F,G=quotient()
    for p,_,_,_ in tests:
        good(F,G,p)
    print('Quotient and discriminant verified. Geometric fibers: 1188 I1, 48 I2, 4 I3, 8 I4, 2 I8.',flush=True)
    total=vu.bounds(F,G,tests,verbose,good,twist)
    check(total==22,'rank sum')
    print(f'Rank over Q(T) at most {total}.',flush=True)
    return total

if __name__=='__main__':
    verify('--verbose' in sys.argv, SMALL if '--small' in sys.argv else TESTS)
