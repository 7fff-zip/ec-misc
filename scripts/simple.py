"""Standalone SageMath recipe for ranks 21 and 22, including lower bounds.

Use sage -python simple.py. Both functions return the curve and the list
of independent sections. Only SageMath and the standard library are used.
"""
from itertools import combinations
from sage.all import QQ, GF, EllipticCurve, prod, matrix

T=QQ['T'].fraction_field().gen()
l=T*T-2*T-1
r=T*T+2*T-1
D0=2*T*(T*T-1)
H=1+T*T

def make(D,L,omissions,extra=None):
    e=[sum(prod(A) for A in combinations(D,i)) for i in range(1,7)]
    S=e[0]/2
    z=(e[1]-S*S)/2
    J=e[2]-2*S*z
    V=e[3]-z*z
    W=e[4]+J
    k=S*S-4*(1+z)
    X=T.parent()['X'].gen()
    C=(S*(X+V)-2*(1+z)*J-2*W)**2+(X-k)*((X+V)**2+4*e[5]*X-4*J*W)
    abscissae=[k]
    for a,b in combinations(D,2):
        abscissae.append(((a+b)**2-S*(a+b)-a*b+z)**2/(1+a*b))
    for I in omissions:
        a=D[I[0]]
        if len(I)==1:
            p,R,w=a,1,a+e[5]/a
        else:
            b=D[I[1]]
            p,R=a+b,(1+a*b).sqrt()
            w=p+(p+R*(a-b))*(p*p-2*S*p+4*(1+z))/(p*p-4*R*R)
        m=2*R-p
        B=2*(S*R-1-z-R*R)
        abscissae.append((R*R*J+W-w*B/2+m*(w*w/4-e[5]))/R-V)
    if extra:
        p,q,s,R,t=extra
        d,u=p*q,p+q
        G=s*s-(d+1)**2*R*R
        U=(d**4+2*d**3-12*d*d-18*d+11)/2
        U+=(d**3+2*d*d-4*d-7)*s*s-(d**4+2*d**3-4*d*d-6*d+5)*R*R
        U-=(d**3+2*d*d+3*d+4)*u*s*R
        U-=G*((2*d+1)*s*s+2*d*u*s*R+(d*d-1)*R*R)/2
        Z=u*s*(G-d*d-2*d+1)+d*R*((d+3)*G+d**3+5*d*d+5*d-1)
        abscissae.extend((U+h*t*Z)/(d+2)-V for h in (1,-1))
    b,a,c,_=C.list()
    A=L**4*(a-c*c/3)
    B=L**6*(b-c*a/3+2*c**3/27)
    assert A.denominator()==B.denominator()==1
    assert A.numerator().gcd(B.numerator()).degree()==0
    E=EllipticCurve(T.parent(),[A,B])
    points=[E(L**2*(x+c/3),L**3*C(x).sqrt()) for x in abscissae]
    return E,points

def rank21():
    h=2*D0
    D=[l*(T*T+2*T+3)*(3*T*T-2*T+1)/(h*r),h*l/r**3,h*r/l**3,
       r*(T*T-2*T+3)*(3*T*T+2*T+1)/(h*l),
       (-T**5+14*T**3-T)/(T**6-7*T**4+7*T**2-1),
       (3*T**6-13*T**4+13*T**2-3)/(4*T*l*r)]
    L=96*D0**2*l**6*r**6/H**3
    return make(D,L,[(2,3),(1,2),(0,1),(5,),(4,)])

def rank22():
    p=(T*T-1)/(2*T)-1
    q=p/(p+1)
    lam=2*p*q
    aux=EllipticCurve([0,-1-lam,0,lam,0])
    M=aux(q*q,q*q*(2*p+1)/(p+1))
    i,j=[q+(U[1]+M[1])/(U[0]-M[0]) for U in (2*M,4*M)]
    h,k=[2*(p-x)/(x*x-1) for x in (i,j)]
    s,R,t=(1+h*k)/(k-h),(h+k)/(k-h),(h*k-1)/(k-h)
    D=[s+t,s-t]
    for u in (p,q):
        a=s+R*u
        d=(a*a+1-u*u).sqrt()
        D.extend([a+d,a-d])
    z=H**2/D0
    F=z**6-8*z**5+24*z**4-64*z**3-64*z**2+512*z-512
    G=5*z**6-136*z**4+320*z**3-64*z**2-512
    L=96*D0**28*(z*z-4)*(F*G)**2
    return make(D,L,[(2,3),(4,5),(0,),(1,)],(p,q,s,R,t))

def certify(E,P,t,primes):
    A,B=E.a4(),E.a6()
    print('Coefficient degrees',A.numerator().degree(),B.numerator().degree(),flush=True)
    F=GF(17)
    assert EllipticCurve(F,[A(t),B(t)]).order()%5
    rows=[]
    for p in primes:
        F=GF(p)
        G=EllipticCurve(F,[A(t),B(t)])
        m,b=divmod(G.order(),5)
        assert not b and m%5
        row=[m*G(x(t),y(t)) if x(t).denominator()%p else G(0) for x,y,z in P]
        Q=next(V for V in row if V)
        rows.append([[j*Q for j in range(5)].index(V) for V in row])
    V=matrix(GF(5),rows)
    assert V.rank()==len(P)==len(primes)
    print(f'At T={t}, matrix rank {V.rank()}, determinant {V.det()} modulo 5.',flush=True)

if __name__=='__main__':
    certify(*rank21(),4,[103,139,157,163,167,179,193,197,223,263,271,277,
                         283,307,311,337,349,359,367,379,383])
    certify(*rank22(),2,[29,101,137,149,199,269,283,419,421,433,499,503,
                         509,563,569,599,617,619,631,677,733,761])
