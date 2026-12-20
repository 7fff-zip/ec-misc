"""Enumerate all rational sections disjoint from zero in the polynomial basis.

Everything uses exact integer arithmetic. See notes/basis.md.
"""
from collections import Counter
from math import isqrt
import verify_basis as vb

def component_map(data,n,bad=vb.BAD):
    # For each I_m choose a common orientation using the distances of differences.
    C = []
    for k,(place,m) in enumerate(bad):
        col = [data[i,i][k] for i in range(n)]
        j = next((i for i,d in enumerate(col) if 0<2*d<m),None)
        if j is not None:
            for i in range(n):
                if i!=j and abs(col[i]-col[j])!=data[i,j][k]:
                    col[i] = -col[i]
        for i in range(n):
            for j in range(i):
                t = (col[i]-col[j])%m
                vb.check(min(t,m-t)==data[i,j][k],'component group consistency')
        C.append((col,m,1 if place is None else len(place)-1))
    return C

def completing_squares(G):
    # Rows of U are obtained by fraction-free elimination of the cross terms.
    U = [row[:] for row in G]
    n = len(U)
    d = 1
    for i in range(n):
        q = U[i][i]
        vb.check(q>0,'nonpositive pivot')
        for j in range(i+1,n):
            for k in range(i+1,n):
                U[j][k],r = divmod(q*U[j][k]-U[j][i]*U[i][k],d)
                vb.check(not r,'nonintegral elimination')
        d = q
    return U

def short(G,bound):
    """Yield one sign of every nonzero vector of squared length at most bound."""
    n = len(G)
    U = completing_squares(G)
    a = [0]*n
    def visit(i,B,nonzero):
        if i<0:
            if nonzero:
                yield bound-B,tuple(a)
            return
        d = U[i][i]
        prev = U[i-1][i-1] if i else 1
        limit = isqrt(B*prev)
        b = sum(U[i][j]*a[j] for j in range(i+1,n))
        low,high = -((limit+b)//d),(limit-b)//d
        if not nonzero:
            low = max(low,0)
        for t in range(low,high+1):
            a[i] = t
            q,r = divmod(B*prev-(t*d+b)**2,d)
            vb.check(not r and q>=0,'nonintegral residual')
            yield from visit(i-1,q,nonzero or t!=0)
    yield from visit(n-1,bound*U[-1][-1],False)

def enumerate_sections(G,C):
    for h,v in short(G,8*52):
        vb.check(h==sum(x*y*z for x,row in zip(v,G) if x for y,z in zip(v,row) if y),'norm check')
        corrections = 0
        for col,m,d in C:
            j = sum(x*y for x,y in zip(v,col))%m
            corrections += d*(8//m)*j*(m-j)
        degree,r = divmod(h+corrections-8*52,16)
        vb.check(not r and degree>=0,'intersection with zero')
        yield h,degree,v

if __name__=='__main__':
    G,data = vb.gram(*vb.read())
    C = component_map(data,len(G))
    rows = list(enumerate_sections(G,C))
    cnt = Counter(d for h,d,v in rows)
    N = min(h for h,d,v in rows)
    print(f'Minimum squared length = {N//8}. Number attaining it = {2*sum(h==N for h,d,v in rows)}.')
    print('Counts for squared lengths up to 52, both signs, indexed by intersection with zero')
    print({k:2*cnt[k] for k in sorted(cnt)})
    print(f'Found {2*cnt[0]} sections disjoint from zero.')
    vb.check(N==320 and cnt=={0:906,1:120,2:471,3:64,4:216},'unexpected enumeration')
