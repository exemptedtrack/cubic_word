"""Cubic mutation replay. Python 3.10+ and NumPy. No network or input files.
All integer tests rely on Python ints. The complex interpolation test uses
pairs of Python ints and includes no floating point operations.
"""
from itertools import product, permutations
import numpy as np
import sys

P = list(permutations(range(3)))
N = range(6)
idx = {p:i for i,p in enumerate(P)}
rev = [idx[p[::-1]] for p in P]

def require(test, name):
    if not test:
        raise ArithmeticError(name)

def accum(rows, n):
    G = [[0]*n for i in range(n)]
    for row in rows.values():
        for i,x in row.items():
            for j,y in row.items():
                G[i][j] += x*y
    return G

def add(rows,k,j,x):
    row = rows.setdefault(k,{})
    row[j] = row.get(j,0)+x

def units(n):
    # Trilinear products on raw matrix units. The normalization contributes
    # n to each output coefficient. No mutation expansion used here.
    rows = {}
    for t in product(list(product(range(n),repeat=2)),repeat=3):
        for j,(r,s,l) in enumerate(P):
            x,y,z = t[r],t[s],t[l]
            if x[1]==y[0] and y[1]==z[0]:
                add(rows,(t,x[0],z[1]),j,n)
    return accum(rows,6)

def expand4(c):
    # 4 times the expansion matrix. Change basis by expanding both vertices.
    A,B = 1+c,1-c
    M = [[0]*12 for i in N]
    for i,(x,y,z) in enumerate(P):
        for f,v in [(0,A),(1,B)]:
            for g,w in [(0,A),(1,B)]:
                left = (x,y)[::1-2*f]
                right = (y,z)[::1-2*f]
                l = ((z,)+left if g else left+(z,))
                r = (right+(x,) if g else (x,)+right)
                M[idx[l]][2*i] += v*w
                M[idx[r]][2*i+1] += v*w
    return M

def qprod(i,j,c):
    if i==0: return j,1
    if j==0: return i,1
    if i==j: return 0,-1
    return 6-i-j, c if (i,j) in ((1,2),(2,3),(3,1)) else -c

def qgram(c):
    rows = {}
    for t in product(range(4),repeat=3):
        for i,p in enumerate(P):
            x,y,z = (t[k] for k in p)
            k,w = qprod(x,y,c)
            l,v = qprod(k,z,c)
            add(rows,(t,l),2*i,w*v)
            k,w = qprod(y,z,c)
            l,v = qprod(x,k,c)
            add(rows,(t,l),2*i+1,w*v)
    return accum(rows,12)

def mul(z,w):
    a,b=z
    x,y=w
    return (a*x-b*y,a*y+b*x)

def check_MM():
    # 4M(x+iy) = A + iB by coefficient interpolation at real 0,1,-1.
    H,L,R=map(expand4,[0,1,-1])
    for x,y in product(range(-2,3),repeat=2):
        v=x*x+y*y
        C=[]
        for i in N:
            row=[]
            for j in range(12):
                a=H[i][j]
                b=(L[i][j]-R[i][j])//2
                e=(L[i][j]+R[i][j])//2-a
                row.append((a+b*x+e*(x*x-y*y), b*y+2*e*x*y))
            C.append(row)
        for i,j in product(N,repeat=2):
            terms=[mul(u,(w[0],-w[1])) for u,w in zip(C[i],C[j])]
            # 6 * (4M)(4M)*, using 6 times the three orthogonal projectors
            odd=3*(int(i==j)-int(i==rev[j]))
            even=3*(int(i==j)+int(i==rev[j]))-1
            target=32+32*v*odd+8*(1+3*v*v)*even
            require(6*sum(z[0] for z in terms)==target and sum(z[1] for z in terms)==0, "block identity")
    print("PASS  25 Gaussian-integer nodes x 36 entries, complex block identity")
    print("      Each real/imaginary part has degree <=4 in each variable.")

def check_incidence():
    D=np.zeros((6,6),dtype=np.int64)
    for j,(x,y,z) in enumerate(P):
        for p,v in [((y,x,z),1),((z,x,y),1),((x,z,y),-1),((y,z,x),-1)]:
            D[idx[p],j]+=v
    I=np.eye(6,dtype=np.int64)
    J=I[rev]
    require(np.array_equal(J@D,D) and np.array_equal(D@J,-D),"reversal")
    require(np.array_equal(D@D.T,6*(I+J)-2*np.ones_like(I)),"incidence")

def check_H():
    G = np.array(units(2),dtype=object)
    for c in [-2,-1,0,1,2]:
        Q = np.array(qgram(c),dtype=object)
        M = np.array(expand4(c),dtype=object)
        require(np.array_equal(16*Q,M.T@G@M),"quaternion Gram")
        for j in range(3):
            h = np.zeros(12,dtype=object)
            h[2*j:2*j+2]=1
            h[2*rev[j]:2*rev[j]+2]=-1
            require(np.array_equal(Q@h,96*c*c*h),"triple")
    print("PASS  independent quaternion evaluation, 5 real nodes x 144 Gram entries")
    print("      Plus three fixed right directions at each node, eigenvalue 96 c^2.")

def numeric():
    def M(c):
        return np.array(expand4(c),complex)/4
    def right(c):
        _,s,Vh=np.linalg.svd(M(c),full_matrices=True)
        return Vh.conj().T[:,6 if c!=0 else 3:]
    def gap(c,d):
        return 3*abs(c*c-d*d)**2/((1+3*abs(c)**4)*(1+3*abs(d)**4))
    def proj(K):
        return K@K.conj().T
    r=3**(-.25)
    C=[0,1,-1,0.1,0.7+0.2j,r,1j*r,2j,1/np.sqrt(3)]
    errs=[0.]*4
    for c in C:
        K=right(c)
        for n in (2,3,4,7):
            b=n**4*(n*n-1)
            g=n**4*(n*n+5)
            G=b*np.eye(6)+n**4*np.ones((6,6))
            U=np.linalg.cholesky(G).T
            sv=np.linalg.svd(U@M(c),compute_uv=False)
            expect=sorted([2*g]+[2*b*abs(c)**2]*3+[b*(1+3*abs(c)**4)/2]*2,reverse=True)
            errs[0]=max(errs[0],np.max(abs(sv**2-expect))/max(expect))
        for d in C:
            if d==0: continue
            Q=right(d)
            f=np.linalg.norm(proj(K)-proj(Q),'fro')**2
            errs[1]=max(errs[1],abs(f-4*gap(c,d)-(3 if c==0 else 0)))
            if c==0: continue
            # (M_c A = M_d) plus isometric identification of nullspaces
            A=np.linalg.pinv(M(c))@M(d)+K@Q.conj().T
            v=[1,abs(d/c),((1+3*abs(d)**4)/(1+3*abs(c)**4))**.5]
            k=max(v)/min(v)
            errs[2]=max(errs[2],np.linalg.norm(M(c)@A-M(d)))
            errs[3]=max(errs[3],abs(np.linalg.cond(A)/k-1))
    require(max(errs)<1e-10, "floating-point checks")
    print("PASS  numerical max errors (squared spectrum relative to largest,")
    print("      projector distance squared, map residual, relative condition)")
    print("     ",*[f"{e:.3e}" for e in errs])
    print("      principal angles at r and i*r, degrees (roundoff near zero)")
    print("     ",np.degrees(np.arccos(np.clip(np.linalg.svd(right(r).conj().T@right(1j*r),compute_uv=False),0,1))))

if __name__=="__main__":
    print("Python",sys.version.split()[0],"NumPy",np.__version__)
    for n in range(2,6):
        G=units(n)
        require(all(G[i][j]==(n**6 if i==j else n**4) for i,j in product(N,repeat=2)),"word Gram")
        print(f"PASS  M_{n} normalized matrix-unit Gram, diag {G[0][0]}, off {G[0][1]}")
    check_incidence()
    print("PASS  integer incidence identities")
    check_MM()
    check_H()
    numeric()
    print("Finite checks supplement the general proof. No Lean formalization.")
