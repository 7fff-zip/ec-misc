"""Standard-library proof of saturation for the polynomial basis, using heights.

Run after verify_upper.py. See notes/basis.md for the mathematical argument.
"""
from math import gcd
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from itertools import combinations
import json
import sys
import verify_model as vm

BASIS = vm.RESULTS / 'rank21_basis.json'
MODEL = BASIS.with_name('rank21.json')
FACTORS = {2:25, 3:11, 7:3, 13:2, 17:2, 19:1, 37:1, 283:1}
# Finite reducible places and infinity. See notes/upper.md for their derivation.
BAD = [([0,1],4), ([-1,1],4), ([1,1],4), (None,4), ([-1,-2,1],8), ([-1,2,1],8)]
mul,add,check = vm.mul,vm.add,vm.require

def trim(a):
    while a and not a[-1]:
        a.pop()
    return a

def scale(a,c):
    return [c*x for x in a]

def primitive(a):
    a = trim(a)
    if not a:
        return []
    d = gcd(*a)
    return [x//d for x in a]

def poly_gcd(a,b):
    # Primitive pseudo-remainder sequence over Z, giving a gcd over Q.
    a,b = primitive(a[:]),primitive(b[:])
    while b:
        while len(a)>=len(b):
            d = gcd(a[-1],b[-1])
            s,t = b[-1]//d,a[-1]//d
            a = scale(a,s)
            for i in range(-1,-len(b)-1,-1):
                a[i] -= b[i]*t
            trim(a)
        a,b = b,primitive(a)
    return a

def exact_div(a,b):
    a = trim(a[:])
    q = [0]*max(0,len(a)-len(b)+1)
    for k in range(len(q)-1,-1,-1):
        q[k],r = divmod(a[len(b)+k-1],b[-1])
        check(not r,'nonintegral quotient')
        for i,c in enumerate(b):
            a[k+i] -= q[k]*c
    check(not any(a),'inexact division')
    return q

def valuation(a,v):
    check(a and v[-1]==1,'valuation input')
    m = len(v)-1
    i = 0
    while len(a)>m:
        # In-place division of a copy by a monic polynomial.
        w = a[:]
        for j in range(len(a)-1,m-1,-1):
            c = w[j]
            for k in range(m):
                w[j-m+k] -= c*v[k]
        if any(w[:m]):
            break
        a = w[m:]
        i += 1
    return i

def sub_x(P,Q):
    # In the polynomial basis, x(P-Q) has reduced denominator d^2.
    x,y,_ = P
    u,v,_ = Q
    h,d = add(y,v),add(x,scale(u,-1))
    g = poly_gcd(h,d)
    h,d = exact_div(h,g),exact_div(d,g)
    den = mul(d,d)
    return trim(add(mul(h,h),scale(mul(add(x,u),den),-1))),den

def norm8(A,B,a,b):
    """Eight times the squared length of a point with reduced x-coordinate a/b."""
    n = max(52+len(b)-1,len(a)-1)
    a2,b2 = mul(a,a),mul(b,b)
    Ab2 = mul(A,b2)
    f = trim(add(scale(a2,3),Ab2))
    g = trim(add(mul(a,add(a2,Ab2)),mul(B,mul(b2,b))))
    check(f and g and n%2==0,'height input')
    h = 8*n
    indices = []
    for v,m in BAD:
        if v is None:
            i = min(2*n-len(f)+1,(3*n-len(g)+1)//2)
        else:
            i = min(valuation(f,v),valuation(g,v)//2)
        check(0<=2*i<=m,'component distance')
        h -= (1 if v is None else len(v)-1)*i*(m-i)*(8//m)
        indices.append(i)
    return h,indices

def entry(arg):
    i,j,A,B,P,Q = arg
    return i,j,norm8(A,B,*sub_x(P,Q))

def gram(A,B,pts):
    n = len(pts)
    H = [[0]*n for _ in pts]
    data = {}
    for i,(x,y,z) in enumerate(pts):
        check(z==[1] and len(x)<=53 and len(y)<=79,'polynomial form')
        H[i][i],data[i,i] = norm8(A,B,x,z)
    jobs = ((i,j,A,B,pts[i],pts[j]) for i,j in combinations(range(n),2))
    with ProcessPoolExecutor(max_workers=16,mp_context=get_context('spawn')) as pool:
        for i,j,(h,J) in pool.map(entry,jobs):
            H[i][j],r = divmod(H[i][i]+H[j][j]-h,2)
            check(not r,'height denominator')
            H[j][i] = H[i][j]
            data[i,j] = data[j,i] = J
    return H,data

def determinant(G):
    # Fraction-free elimination. Positive leading minors also certify positive definiteness.
    H = [row[:] for row in G]
    n = len(H)
    d = 1
    for i in range(n):
        q = H[i][i]
        check(q>0,'nonpositive leading minor')
        for j in range(i+1,n):
            for k in range(i+1,n):
                H[j][k],r = divmod(q*H[j][k]-H[j][i]*H[i][k],d)
                check(not r,'Bareiss division')
        d = q
    return d

def saturation(A,B,P,ells,verbose=False,t=4):
    a,b = vm.evaluate(A,t),vm.evaluate(B,t)
    V = [tuple(vm.evaluate(f,t) for f in Q) for Q in P]
    rows = {ell:[] for ell in ells}
    primes = {ell:[] for ell in ells}
    n = len(P)
    for p in range(7,6000):
        if not vm.prime(p) or (4*a**3+27*b*b)%p==0:
            continue
        N = vm.order(a,b,p)
        for ell in ells:
            if len(rows[ell])==n or p==ell or N%ell or (N//ell)%ell==0:
                continue
            try:
                r = vm.row((a,b,V),p,ell)
            except StopIteration:
                continue
            if vm.rank([w[:] for w in rows[ell]]+[r[:]],ell)>len(rows[ell]):
                rows[ell].append(r)
                primes[ell].append(p)
        if all(len(r)==n for r in rows.values()):
            break
    for ell in ells:
        rank = vm.rank(rows[ell],ell) if rows[ell] else 0
        check(rank==n,'incomplete saturation at '+str(ell))
        print(f'Saturation at {ell}, rank {rank} modulo {ell}, last prime {primes[ell][-1]}.')
        if verbose:
            print(primes[ell])

def read():
    L = json.loads(BASIS.read_text())
    check(L['ainvs']==json.loads(MODEL.read_text())['ainvs'],'same equation')
    A,B = [vm.poly(f) for f in L['ainvs'][3:]]
    P = [vm.point(q) for q in L['points']]
    check(len(P)==21,'size of basis')
    return A,B,P

def main(verbose=False):
    vm.verify(BASIS)
    A,B,P = read()
    G,data = gram(A,B,P)
    if verbose:
        print('Eight times the Gram matrix')
        for row in G:
            print(*row)
    D,r = divmod(determinant(G),8**len(P))
    check(not r,'integral determinant')
    print(f'Height determinant = {D}',flush=True)
    for ell,e in FACTORS.items():
        check(vm.prime(ell),'factor primality')
        D,r = divmod(D,ell**e)
        check(not r,'determinant factor')
    check(D==1,'complete factorization')
    saturation(A,B,P,[q for q,e in FACTORS.items() if q==2 or e>=2],verbose)
    print('The polynomial subgroup is saturated. With the upper bound it is the full group.')

if __name__=='__main__':
    main('--verbose' in sys.argv)
