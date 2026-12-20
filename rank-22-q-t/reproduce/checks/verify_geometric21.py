"""Standard-library checks for the geometric rank of the degree-312 model.

See notes/geometric21.md for the argument at the two degenerations.
The SageMath implementation in geometric21.py uses different polynomial and
matrix routines. With --verbose, print the normalized polynomials as well.
"""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from multiprocessing import get_context
import json
import sys
import verify_model as vm
import verify_upper as vu
from verify_geometric22 import cyclotomic
from verify_upper import add, mul, power, scale, check, divmod_poly, coprime

SUPPORT = [-1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53,
           61, 101, 113, 137, 139, 181, 233, 443, 479, 599, 809, 1249, 1399,
           1613, 825883, 540199823, 999422783, 25004915687, 6535103638519,
           258045780841357, 2856844207109532524073253]
# Distinct prime divisors of n-1 for the entries too large for trial division.
FACTORS = {6535103638519: [2,3,7,13,3989684761],
           258045780841357: [2,3,41,1223,10459751],
           2856844207109532524073253: [2,3,7,4858578583519613136179],
           4858578583519613136179: [2,17,4611575399,30987104783]}
SIGNS = [47,59,67,71,73,79,83,89,97,103,109,127,131,151,157,163,167,173,
         179,191,193,197,199,211,223,227,229,239,241,251,257,263,271,277,
         281,293,311]

def remove_factors(n, divisors):
    check(n>0, 'nonzero integer')
    for d in divisors:
        check(1<d and n%d==0, 'listed divisor')
        while n%d==0:
            n //= d
    check(n==1, 'complete factor list')

@lru_cache(None)
def prime(n):
    if n < 10**12:
        return vm.prime(n)
    divisors = FACTORS[n]
    remove_factors(n-1,divisors)
    # A unit of exact order n-1 implies primality.
    return (all(prime(q) for q in divisors) and
            any(pow(a,n-1,n)==1 and
                all(pow(a,(n-1)//q,n)!=1 for q in divisors)
                for a in range(2,200)))

def resultant(a,b):
    """Absolute determinant of the Sylvester matrix by fraction-free elimination."""
    rows = []
    m,n = len(a)-1,len(b)-1
    for v,l in [(a,n),(b,m)]:
        rows.extend([0]*i+v+[0]*(l-i-1) for i in range(l))
    d = 1
    for k in range(m+n-1):
        h = next(i for i in range(k,m+n) if rows[i][k])
        rows[k],rows[h] = rows[h],rows[k]
        r = rows[k]
        for s in rows[k+1:]:
            for j in range(k+1,m+n):
                s[j],rem = divmod(r[k]*s[j]-s[k]*r[j],d)
                check(rem==0,'Sylvester determinant')
        d = r[k]
    return abs(rows[-1][-1])

def derivative(a):
    return [i*x for i,x in enumerate(a)][1:]

def discriminant_factor(F,G):
    D = add(scale(power(F,3),4),scale(power(G,2),27))
    K = power([1,-4],4)
    J = []
    for i in range(2,36):
        c = D[i]
        J.append(c)
        for j,k in enumerate(K):
            D[i+j] -= c*k
    check(not any(D) and J[-1], 'degree-33 factor')
    return J

def validate_support(F,G,J):
    # |Res(J,J')| = |lc(J) disc(J)|, avoiding division by the leading coefficient.
    n = (6*abs(F[-1]*G[-1])*resultant(F,G)*resultant(J,derivative(J))
         *resultant([0,1,-4],J))
    check(all(prime(p) for p in SUPPORT[1:]), 'primality')
    remove_factors(n,SUPPORT[1:])
    print('Verified the 36 possible finite primes of ramification.',flush=True)

def ord5(x):
    check(x,'nonzero coefficient')
    i = 0
    while x%5==0:
        i += 1
        x //= 5
    return i

def local(F,G,J):
    data = json.loads(vu.MODEL.with_name('rank21_basis.json').read_text())
    check(data['ainvs']==json.loads(vu.MODEL.read_text())['ainvs'], 'same equation')
    A,B = map(vm.poly,data['ainvs'][3:])
    def section(i):
        x,y,z = vm.point(data['points'][i-1])
        vm.check_curve(A,B,(x,y,z))
        check(z==[1],'polynomial')
        return x,y,add(scale(mul(x,x),3),A)
    for p,r in ((5,0),(181,-20)):
        check(F[-1]*G[-1]*J[-1]%p and coprime(F,G,p),'fiber degrees')
        Q,rem = divmod_poly(J,power([-r,1],2),p)
        check(not rem and vm.evaluate(Q,r)%p and coprime(Q,derivative(Q),p)
              and coprime(J,[1,-4],p), 'one double root')
    check([ord5(c) for c in J[:3]]==[3,1,0], 'Newton polygon')
    for i,e in [(1,3),(3,4)]:
        x,y,f = section(i)
        for p,k in [(0,2),(5,e)]:
            v = min(j for s in (f,y) for j,c in enumerate(s) if (c%p if p else c))
            check(v==k,'distance at T = 0')
    print('At 5, verified the Newton polygon and distances for sections 1 and 3.',flush=True)
    check(J[0]%181,'no further collision')
    x,y,f = section(4)
    points = [t for t in range(181)
              if (4*t*t*(t*t-1)**2+20*(t*t+1)**4)%181==0]
    check(len(points)==8,'eight rational preimages')
    for t in points:
        check(vm.evaluate(x,t)%181 and not vm.evaluate(y,t)%181
              and not vm.evaluate(f,t)%181, 'new node')
    print('At 181, section 4 hits the nodes at',points,flush=True)

def multiplicity(L,b,p):
    k = 0
    while vm.evaluate(L,b)%p==0:
        L,rem = divmod_poly(L,[-b,1],p)
        check(not rem and L, 'linear division')
        k += 1
    return k,L

def calc(job):
    F,G,j,p = job
    if p!=181:
        vu.good(F,G,p)
    _,m,n,_ = vu.TESTS[j]
    n -= int(p==181)
    a,b = [vu.reduce(f,p) for f in vu.twist(F,G,j)]
    C = {(I,J):vu.coefficients((a,b,p,(p-1)//2-J+I*p))
         for I in (1,0) for J in (0,1)}
    L = vu.compute(a,b,p,m,n,C)
    H = vu.reduce(L,p)
    check(len(H)==n+2-m and H[m-1] and not any(H[:m-1]), 'normalization')
    v,_ = multiplicity(H,1,p)
    w,R = multiplicity(H,-1,p)
    if j<4 or p==193:
        check((v,w)==[(3,0),(4,0),(3,0),(1,0),(5,1)][j], 'cyclotomic part')
        cyclotomic(R,p,n,v)
    return (j,p,v,w,L)

def main(verbose=False):
    F,G = vu.quotient(vu.MODEL)
    J = discriminant_factor(F,G)
    validate_support(F,G,J)
    local(F,G,J)
    tests = [(0,97),(1,97),(2,181),(3,193)]+[(4,p) for p in SIGNS]
    with ProcessPoolExecutor(max_workers=16,mp_context=get_context('spawn')) as pool:
        out = list(pool.map(calc,[(F,G,j,p) for j,p in tests]))
    rows = []
    for j,p,v,w,L in out:
        if verbose:
            print(j,p,L,flush=True)
        if j==4:
            check((v,w) in ((5,1),(6,0)), 'sign test')
            bits = [int(pow(q,(p-1)//2,p)==p-1) for q in SUPPORT]
            check(bits[SUPPORT.index(5)]==w, 'character 5')
            rows.append(bits)
    check(len(rows)==len(SUPPORT)==vm.rank(rows,2)==37, 'character uniqueness')
    print('Negative signs at',[p for j,p,v,w,L in out if j==4 and w])
    print('The only possible quadratic character is 5, excluded by the local argument.')
    print('Geometric rank at most 21 by notes/geometric21.md.',flush=True)

if __name__=='__main__':
    main('--verbose' in sys.argv)
