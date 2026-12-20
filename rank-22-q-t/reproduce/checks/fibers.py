"""Bad fibers, closed points and splitting tests for the rank-21 example."""
from fractions import Fraction as Q
import json
import verify_model as vm
import verify_upper as vu

add,mul,power,scale,check = vu.add,vu.mul,vu.power,vu.scale,vu.check

def discriminant(A,B):
    return scale(add(scale(power(A,3),4),scale(power(B,2),27)),-16)

def monic(P):
    return [Q(c,P[-1]) for c in P]

def irreducible33(P):
    # Rabin irreducibility test with 33=3*11.
    p = 67
    check(vm.prime(p) and len(P)==34 and P[-1]%p,'degree 33')
    def modmul(A,B):
        return vu.divmod_poly(mul(A,B),P,p)[1]
    y = [0,1]
    for i in range(1,34):
        a,b = [1],y
        e = p
        while e:
            if e%2:
                a = modmul(a,b)
            b = modmul(b,b)
            e //= 2
        y = a
        if i in (3,11):
            check(vu.coprime(P,add(y,[0,-1]),p),'degree 33 subfield')
    check(y==[0,1],'Frobenius identity')

def main():
    F,G = vu.quotient(vu.MODEL)
    obj = json.loads(vu.MODEL.read_text())
    A,B = [vm.poly(f) for f in obj['ainvs'][3:]]
    H = [1,0,1]
    N = [0,0,4,0,-8,0,4]
    # Remove q^2 (1-4q)^4 first, so that only a degree-33 test is needed.
    W = power([1,-4],4)
    D = discriminant(F,G)
    P = []
    for i in range(2,len(D)-4):
        c = D[i]
        P.append(c)
        for j,w in enumerate(W):
            D[i+j] -= c*w
    check(not any(D),'quotient discriminant')
    irreducible33(P)
    nq = -monic(P)[0]
    nv = 4**33*vm.evaluate(monic(P),Q(1,4))
    check(nq==Q(3**12*5**3*7**2,2**75*41**3),'norm of q')
    check(nv==-Q(2**34,3**12*41**3),'norm of 1-4q')
    R = []
    for i,c in enumerate(P):
        R = add(R,scale(mul(power(N,i),power(H,132-4*i)),c))
    lead = -2**20*3**36*5**3*7**2
    check(16*R[-1]==lead and len(R)==265,'leading coefficient')
    small = mul(power([0,-1,0,1],4),power([1,0,-6,0,1],8))
    check(scale(mul(small,R),16)+[0]*4==discriminant(A,B),'full discriminant')
    check(vm.no_common(A,B,65521),'no simultaneous zeros')
    for t,u in [(0,81),(Q(1,4),48)]:
        check(2*vm.evaluate(F,t)*u**2==-9*vm.evaluate(G,t) and vm.evaluate(F,t),'split slopes')
    check(-9*B[-1]==2*A[-1]*81**2,'infinity')
    p,t = 359,-5
    der = [i*c for i,c in enumerate(R)][1:]
    check(vm.prime(p) and vm.evaluate(R,t)%p==0 and vm.evaluate(der,t)%p,'simple local root')
    check(6*vm.evaluate(B,t)%p==290 and pow(290,(p-1)//2,p)==p-1,'nonsplit node')
    print('Four split I4 fibers over Q at 0, 1, -1, infinity.')
    print('Four split I8 fibers over Q(sqrt(2)) at the roots of T^4-6T^2+1.')
    print('264 geometric I1 fibers over one degree-264 point, nonsplit over its residue field.')
    print('Total discriminant degree 312. Conductor degree 272.')

if __name__=='__main__':
    main()
