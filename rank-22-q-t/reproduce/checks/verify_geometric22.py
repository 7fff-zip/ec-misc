"""Exact geometric rank of the rank-22 example. Standard library only.

Use the primes with a single double root of J_297. See notes/geometric22.md
for the resolution, specialization and height argument.
"""
from functools import lru_cache
import sys,json
import verify_model as vm, verify_upper as vu, verify_upper22 as cert
from verify_upper import add,mul,scale,check,divmod_poly,coprime

TESTS=[(149,28,309,11),(149,29,311,1),(179,29,311,1),(179,29,311,9)]

def collision(F,G,p):
    z,i={149:(33,4),179:(47,3)}[p]
    simple,J=cert.factors(F,G)
    check(vm.prime(p) and F[-1]*G[-1]*J[-1]*simple[-1]%p,'prime and degrees')
    check(coprime(F,G,p) and coprime(simple,J,p),'coprime')
    H,rem=divmod_poly(J,mul([-z,1],[-z,1]),p)
    check(not rem and vm.evaluate(H,z)%p,'one double root')
    for f in (simple,H):
        check(coprime(f,[j*c for j,c in enumerate(f)][1:],p),'squarefree')
    n=cert.MODEL.with_name('rank22_basis.json')
    curve=json.loads(n.read_text())
    check(curve['ainvs']==json.loads(cert.MODEL.read_text())['ainvs'],'same surface')
    A,B=[vm.poly(c) for c in curve['ainvs'][3:]]
    P=vm.point(curve['points'][i-1])
    vm.check_curve(A,B,P)
    x,y,d=P
    check(d==[1],'integral coordinates')
    t0=[t for t in range(p) if ((1+t*t)**2-2*t*(t*t-1)*z)%p==0]
    check(len(t0)==4,'four rational points above the collision')
    for t in t0:
        u,v=vm.evaluate(x,t),vm.evaluate(y,t)
        check(not v%p and not (3*u*u+vm.evaluate(A,t))%p,'hit node')
        check(u%p,'noncuspidal')
    print(f'At {p}, double root {z}, points {t0}, all hit by basis section {i}.',flush=True)

def cyclotomic(L,p,n,bound):
    """Exclude any extra root of unity, including one of order divisible by p."""
    # Six distinct prime factors force phi(k) >= 1*2*4*6*10*12.
    # With at most five, k/phi(k) <= 2310/480 < 5.
    check(n<5760,'bound on totients')
    R=L
    for _ in range(bound):
        R,rem=divmod_poly(R,[1,-1],p)
        check(not rem,'expected root')
    @lru_cache(None)
    def phi(k):
        if k==1:return [p-1,1]
        q=next(x for x in range(2,k+1) if k%x==0)
        v=phi(k//q)
        w=[c for a in v for c in [a]+[0]*(q-1)][:q*(len(v)-1)+1]
        if (k//q)%q:
            w,rem=divmod_poly(w,v,p)
            check(not rem,'cyclotomic division')
        return w
    count=0
    totient=list(range(5*n+1))
    for q in range(2,len(totient)):
        if totient[q]==q:
            for i in range(q,len(totient),q):
                totient[i]-=totient[i]//q
    for k in range(1,5*n+1):
        if totient[k]>=len(R):continue
        f=phi(k)
        check(len(f)==totient[k]+1,'cyclotomic degree')
        check(divmod_poly(R,f,p)[1],f'extra cyclotomic factor {k}')
        count+=1
    print(f'At {p}, no additional cyclotomic factor ({count} tests).',flush=True)

def probe(L,p,j):
    q,m,n,bound=TESTS[j]
    check(p==q and len(L)==n-m+2,'normalization')
    cyclotomic(L,p,n,bound)

def main(verbose=False):
    F,G=cert.quotient()
    cert.good(F,G,647)
    total=vu.bounds(F,G,TESTS,verbose,collision,cert.twist,probe)
    check(total==22,'rank sum')
    print('Geometric rank at most 22 by the collision argument.',flush=True)
if __name__=='__main__':main('--verbose' in sys.argv)
