"""Standalone verification of the lower bound over Q(T). Python 3, no dependencies."""
from pathlib import Path
from math import isqrt
import json,os,re,sys

# The verification driver can point all checks at a freshly rebuilt directory.
RESULTS = Path(os.environ.get("QT_SURFACE_DATA", Path(__file__).resolve().parents[1] / "results"))

def require(test,reason):
    if not test:raise ValueError(reason)
def poly(s):
    require(re.fullmatch(r'-?[0-9]+(?:\*T\^[0-9]+)?(?:[-+][0-9]+(?:\*T\^[0-9]+)?)*',s),'polynomial syntax')
    a=[]
    for term in s.replace('-','+-').strip('+').split('+'):
        c,_,d=term.partition('*T^')
        d=int(d or 0)
        require(len(a)<=d,'out of order or duplicate coefficient')
        a.extend([0]*(d-len(a)))
        a.append(int(c))
    return a
def point(data):
    coords=[];zs=[]
    for j,w in zip((2,3),data,strict=True):
        if w.startswith('('):
            num,z=w[1:].split(')/(')
            require(z.endswith(')^'+str(j)),'denominator power')
            z=poly(z[:-3])
        else:num,z=w,[1]
        coords.append(poly(num));zs.append(z)
    require(zs[0]==zs[1] and any(zs[0]),'invalid common denominator')
    return (*coords,zs[0])
def mul(a,b):
    v=[0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        if c:
            for j,d in enumerate(b):
                if d:v[i+j]+=c*d
    return v
def add(a,b):
    c=a+[0]*max(0,len(b)-len(a))
    for j,x in enumerate(b):c[j]+=x
    return c
def check_curve(A,B,Q):
    x,y,z=Q
    z2=mul(z,z)
    lhs=mul(y,y)
    rhs=add(mul(mul(x,x),x),mul(mul(z2,z2),add(mul(A,x),mul(B,z2))))
    require(not any(add(lhs,[-v for v in rhs])),'section equation')
def evaluate(a,t):
    v=0
    for u in reversed(a):v=v*t+u
    return v
def prime(p):
    return p>=2 and all(p%q for q in range(2,isqrt(p)+1))
def no_common(A,B,p):
    def trim(x):
        while x and not x[-1]:x.pop()
        return x
    a,b=[[x%p for x in q] for q in (A,B)]
    if not prime(p) or not a[-1] or not b[-1]:return False
    while b:
        d=pow(b[-1],-1,p)
        while len(a)>=len(b):
            q=d*a[-1]%p
            k=len(a)-len(b)
            for i,x in enumerate(b):a[k+i]=(a[k+i]-q*x)%p
            trim(a)
        a,b=b,a
    return len(a)==1
def degree_j(A,B):
    """Check that the coefficients have no common zero, or precisely the
    type IV contribution of the degree-2048 example. Work in Z[T]."""
    d=max(3*len(A)-3,2*len(B)-2)
    if no_common(A,B,65521):return d
    require((len(A),len(B))==(705,1057),'unexpected common factor')
    # R(z) = z^4-8z^3+64, z=(1+T^2)^2/(2T(T^2-1)).
    U,V=[1,0,2,0,1],[0,-2,0,2]
    fourth=lambda x:mul(mul(x,x),mul(x,x))
    R=add(add(fourth(U),[-8*w for w in mul(mul(U,U),mul(U,V))]),
          [64*w for w in fourth(V)])
    def quotient(a,b):
        q=[0]*(len(a)-len(b)+1)
        w=a[:]
        require(b[-1]==1,'monic divisor')
        for i in reversed(range(len(q))):
            q[i]=w[i+len(b)-1]
            for j,c in enumerate(b):w[i+j]-=c*q[i]
        require(not any(w),'exact polynomial division')
        return q
    a,b=[quotient(g,mul(R,R)) for g in (A,B)]
    require(no_common(a,b,65521) and no_common(b,R,65521),'common zeros')
    return d-4*(len(R)-1)

def order(a,b,p):
    require(prime(p) and p>3 and (4*a**3+27*b*b)%p,'bad reduction')
    return 1+sum((1 if not y else 2 if pow(y,(p-1)//2,p)==1 else 0)
                 for x in range(p) for y in [(x**3+a*x+b)%p])
def row(abc,p,ell):
    a,b,points=abc
    m,r=divmod(order(a,b,p),ell)
    require(not r and m%ell,'auxiliary valuation')
    def plus(P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P;u,v=Q
        if x==u and (y+v)%p==0:return None
        w=((3*x*x+a)*pow(2*y,-1,p) if x==u else (y-v)*pow(x-u,-1,p))%p
        z=(w*w-x-u)%p
        return z,(w*(x-z)-y)%p
    def times(k,P):
        Q=None
        while k:
            if k%2:Q=plus(Q,P)
            k//=2;P=plus(P,P)
        return Q
    images=[]
    for x,y,z in points:
        w=pow(z,-1,p)
        P=(x*w*w%p,y*w**3%p)
        images.append(times(m,P))
    G=next(Q for Q in images if Q is not None)
    lookup={times(j,G):j for j in range(ell)}
    require(len(lookup)==ell and times(ell,G) is None,'group order')
    return [lookup[Q] for Q in images]
def rank(M,ell):
    n=0
    for col in range(len(M[0])):
        pivot=next((i for i in range(n,len(M)) if M[i][col]),None)
        if pivot is None:continue
        M[n],M[pivot]=M[pivot],M[n]
        r=pow(M[n][col],-1,ell)
        for i in range(n+1,len(M)):
            x=r*M[i][col]
            M[i]=[(a-x*b)%ell for a,b in zip(M[i],M[n])]
        n+=1
    return n
def verify(path,t=None,ell=5):
    obj=json.loads(Path(path).read_text())
    require(set(obj)=={'ainvs','points','primes','commentary'},'keys')
    require(obj['ainvs'][:3]==['0']*3,'short model')
    A,B=map(poly,obj['ainvs'][3:])
    pts=list(map(point,obj['points']))
    if t is None:t=5 if len(A)==97 and len(pts)==21 else (4 if len(pts)==21 else 2)
    degree=degree_j(A,B)
    require(degree>0,'constant j')
    print(f'Degree of j = {degree}',flush=True)
    for Q in pts:check_curve(A,B,Q)
    print(f'{len(pts)} exact identities over Z[T]',flush=True)
    a,b=evaluate(A,t),evaluate(B,t)
    specialized=[tuple(evaluate(c,t) for c in Q) for Q in pts]
    q,*primes=map(int,obj['primes'])
    require(prime(ell) and q!=ell and order(a,b,q)%ell,'specialization torsion test')
    require((4*a**3+27*b*b)!=0 and all(z for x,y,z in specialized),'specialization')
    r=rank([row((a,b,specialized),p,ell) for p in primes],ell)
    require(r==len(pts),'independence')
    print(f'At T = {t}, reduction matrix rank over F_{ell} = {r}')
    print(f'Proved rank at least {r} over Q(T).')
if __name__=='__main__':
    default=RESULTS/'rank21.json'
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else default)
