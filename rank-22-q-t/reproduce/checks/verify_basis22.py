"""Verify the Mordell-Weil lattice for rank22_basis.json using standard Python.

The height calculation uses good reduction at 647. See notes/basis22.md.
"""
from collections import Counter
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import json,sys
import verify_model as vm, verify_upper as vu, verify_basis as vb
import verify_upper22 as cert
from fibers22 import BAD
from sections import component_map,short
from verify_upper import add,scale,check,packed

PATH=cert.MODEL.with_name('rank22_basis.json')
FACTORS={2:105,3:19,7:3,13:1,19:2,31:1,43:1,1231:1,246330817:1,14600192309:1}
p=647
def red(a):
    return vu.reduce(a,p)

def mul(a,b):
    if not a or not b:return []
    check(min(len(a),len(b))*p*p<2**64,'polynomial packing')
    u=packed(a)*packed(b)
    return [c%p for c in memoryview(u.to_bytes(8*(len(a)+len(b)-1),'little')).cast('Q')]

def gcd(a,b):
    while b:a,b=b,vu.divmod_poly(a,b,p)[1]
    return a

def divide(a,b):
    q,r=vu.divmod_poly(a,b,p)
    check(not r,'polynomial division')
    return q

def valuation(a,v):
    # Check that every geometric root of this factor has the same order
    # whenever it is used. For the distance only the minimum matters.
    n=0
    while True:
        q,r=vu.divmod_poly(a,v,p)
        if r:
            return n,r
        a=q
        n+=1

def sub_x(P,Q):
    x,y,_=P
    u,v,_=Q
    h,d=red(add(y,v)),red(add(x,scale(u,-1)))
    check(d,'distinct abscissae')
    g=gcd(h,d)
    h,d=divide(h,g),divide(d,g)
    den=mul(d,d)
    return red(add(mul(h,h),scale(mul(red(add(x,u)),den),-1))),den

def norm(A,B,a,b):
    n=max(224+len(b)-1,len(a)-1)
    a2,b2=mul(a,a),mul(b,b)
    Ab2=mul(A,b2)
    f=red(add(scale(a2,3),Ab2))
    g=red(add(mul(a,red(add(a2,Ab2))),mul(B,mul(b2,b))))
    check(f and g and n%2==0,'height input')
    h=24*n
    indices=[]
    for v,m in BAD:
        if v is None:
            i=min(2*n-len(f)+1,(3*n-len(g)+1)//2)
        else:
            t,r=valuation(f,v)
            u,s=valuation(g,v)
            i=min(t,u//2)
            # If f or g has extra vanishing on a subset of the roots,
            # the distance can only change where both bounds increase.
            U=r if t==i else []
            V=gcd(s,v) if u==2*i+1 else (red(v) if u>2*i+1 else [1])
            if u==2*i and i*2<m:
                # g is a square up to a unit at a node. Check the
                # stronger sufficient condition that s is a unit.
                V=gcd(s,v)
            check(i*2==m or vu.coprime(U,V,p),'nonuniform components')
        check(0<=2*i<=m,'component distance')
        h-=(1 if v is None else len(v)-1)*i*(m-i)*(24//m)
        indices.append(i)
    return h,indices

def job(args):
    i,j,A,B,P,Q=args
    return i,j,norm(A,B,*sub_x(P,Q))

def gram(A,B,P):
    A,B=red(A),red(B)
    P=[tuple(map(red,Q)) for Q in P]
    n=len(P)
    H=[[0]*n for _ in P]
    I={}
    for i,(x,y,z) in enumerate(P):
        H[i][i],I[i,i]=norm(A,B,x,z)
    jobs=((i,j,A,B,P[i],P[j]) for i,j in combinations(range(n),2))
    with ProcessPoolExecutor(max_workers=16,mp_context=get_context('spawn')) as pool:
        for i,j,(d,c) in pool.map(job,jobs):
            H[i][j],r=divmod(H[i][i]+H[j][j]-d,2)
            check(not r,'denominator bound')
            H[j][i]=H[i][j]
            I[i,j]=I[j,i]=c
    return H,I

def count(G,I):
    C=component_map(I,len(G),BAD)
    counts=Counter()
    heights=Counter()
    for h,v in short(G,24*224):
        check(h==sum(x*y*z for x,row in zip(v,G) if x for y,z in zip(v,row) if y),'norm check')
        corr=0
        for col,m,d in C:
            j=sum(x*y for x,y in zip(v,col))%m
            corr+=d*(24//m)*j*(m-j)
        degree,r=divmod(h+corr-24*224,48)
        check(not r and degree>=0,'intersection with zero')
        counts[degree]+=2
        heights[h]+=2
    from fractions import Fraction
    print(f'Minimum squared height = {Fraction(min(heights),24)}, attained by {heights[min(heights)]} sections.')
    print('Counts through squared height 224 by intersection with the zero section',dict(sorted(counts.items())))
    check(min(heights)==4496 and counts[0]==1134,'enumeration')
    print(f'{counts[0]} nonzero sections are disjoint from the zero section.')

def main(verbose=False):
    data=json.loads(PATH.read_text())
    check(data['ainvs']==json.loads(cert.MODEL.read_text())['ainvs'],'same surface')
    A,B=map(vm.poly,data['ainvs'][3:])
    pts=[vm.point(q) for q in data['points']]
    check(len(pts)==22 and all(z==[1] and len(x)<=225 and len(y)<=337 for x,y,z in pts),'polynomial basis')
    vm.verify(PATH)
    cert.good(*cert.quotient(),p)
    H,I=gram(A,B,pts)
    if verbose:
        print('24 times the height pairing')
        for row in H:print(*row)
    D=vb.determinant(H)
    print(f'Determinant of the scaled pairing = {D}.',flush=True)
    for ell,e in FACTORS.items():
        check(vm.prime(ell),'prime factor')
        D,r=divmod(D,ell**e)
        check(not r,'determinant factor')
    check(D==1,'complete factorization')
    vb.saturation(A,B,pts,[q for q,e in FACTORS.items() if e>=2],verbose,t=2)
    print('The polynomial points are saturated. With the upper bound they form a basis.',flush=True)
    count(H,I)

if __name__=='__main__':main('--verbose' in sys.argv)
