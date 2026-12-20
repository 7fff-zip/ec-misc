"""Independent exact rank verification of the degree 288, 504 and 792 surfaces.
Run with standard Python from any directory. See notes/variants.md."""
import json
import sys
import verify_model as vm
import verify_upper as vu
from verify_upper import add,mul,scale,power,check,coprime,divmod_poly

TESTS={
    288: [(137,6,62,10),(167,7,64,5),(163,7,65,2),(137,7,65,4)],
    504: [(229,11,110,5),(269,11,110,5),(241,11,111,9),(257,12,113,2)],
    '504b': [(239,11,115,5),(239,11,115,5),(239,11,116,9),(257,12,118,2)],
    792: [(379,17,185,5),(379,17,185,5),(379,17,186,9),(383,18,188,2)]
}
def get(degree):
    path=vu.MODEL.with_name(f'rank21_degree{degree}.json')
    model=json.loads(path.read_text())
    if degree=='504b':degree=504
    c=3 if degree==288 else 1
    def rep(P,d):
        check(len(P)==4*d+1 and P[-1],'degree')
        V=[]
        for i in range(d,-1,-1):
            t=P[2*(d+i)]
            V.append(t)
            Q=[0]*(2*(d-i))+scale(power([c*c,0,0,0,1],i),-t)
            P=add(P,Q)
        check(not any(P),'quotient identity')
        return V[::-1]
    F,G=[rep(vm.poly(v),degree//e) for v,e in zip(model['ainvs'][3:],(12,8),strict=True)]
    return c,F,G

def verify(degree,verbose=False):
    c,F,G=get(degree)
    # Work in the quotient parameter z=T^2+c^2/T^2.
    if degree==288:
        multiple=[(6,4),(10,2)]
        deg=63
    elif degree=='504b':
        multiple=[(1,2),(-1,2),(2,2)]
        deg=112
    elif degree==792:
        multiple=[(2,2)]
        deg=178
    else:
        multiple=[(1,8),(2,2),(7,2)]
        deg=109
    D=add(scale(power(F,3),4),scale(power(G,2),27))
    factors=[1]
    exclude=[1]
    for v,e in multiple:
        factors=mul(factors,power([-v,1],e))
        exclude=mul(exclude,[-v,1])
    extra={'504b':[[-13,0,1]],792:[[4,-28,1],[68,4,1],[-52,12,3],[20,-12,5]]}
    for h in extra.get(degree,[]):
        exclude=mul(exclude,h)
        factors=mul(factors,power(h,2))
    exclude=mul(exclude,[2*c,1])
    R=D[:]
    Q=[0]*(len(D)-len(factors)+1)
    for j in reversed(range(len(Q))):
        w,rem=divmod(R[j+len(factors)-1],factors[-1])
        check(not rem,'exact division')
        Q[j]=w
        for k,r in enumerate(factors):
            R[j+k]-=w*r
    while Q and Q[-1]==0:
        Q.pop()
    check(not any(R) and len(Q)==deg+1,'factor degrees')
    def good(F,G,p):
        check(vm.prime(p) and p>3 and F[-1]*G[-1]*Q[-1]*exclude[-1]%p,'prime and degrees')
        check(coprime(F,G,p) and coprime(Q,exclude,p),'collisions')
        deriv=lambda f:[j*v for j,v in enumerate(f)][1:]
        check(coprime(Q,deriv(Q),p) and coprime(exclude,deriv(exclude),p),'squarefreeness')
    def twist(F,G,j):
        d=[[1],[-2*c,1],[2*c,1],[-4*c*c,0,1]][j]
        return mul(F,power(d,2)),mul(G,power(d,3))
    total=vu.bounds(F,G,TESTS[degree],verbose,good,twist)
    check(total==21,'rank sum')
    print(f'Model {degree}, rank at most {total}.',flush=True)
    return total

if __name__=='__main__':
    labels = [v for v in sys.argv[1:] if v != '--verbose']
    for degree in ([v if v == '504b' else int(v) for v in labels] or TESTS):
        check(degree in TESTS,'expected 288, 504, 504b or 792')
        vm.verify(vu.MODEL.with_name(f'rank21_degree{degree}.json'))
        verify(degree,'--verbose' in sys.argv)

