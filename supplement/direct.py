"""Direct dense matrix-product cross-check. No factorization or imports from verify.py."""
import itertools
import math
import numpy as np

def matrix(n,c):
    e=np.eye(n*n).reshape(n*n,n,n)*math.sqrt(n)
    x,y,z=(e[:,None,None],e[None,:,None],e[None,None,:])
    def m(u,v):
        return (u@v+v@u+c*(u@v-v@u))/2
    cols=[]
    for p,q,r in itertools.permutations((x,y,z)):
        # Input basis sqrt(n) Eij. Divide output entries by sqrt(n)
        # to obtain coordinates in that basis.
        cols.extend([m(m(p,q),r).ravel(),m(p,m(q,r)).ravel()])
    return np.column_stack(cols)/math.sqrt(n)

def normalized_resid(a,b):
    return np.linalg.norm(a-b)/max(1,np.linalg.norm(b))

for n in (2,3,4):
    r=3**(-.25)
    mx=0
    ks={}
    for c in (0,1,-1,1/np.sqrt(3),-0.2,0.6+0.7j,1.1-1.3j,r,1j*r):
        E=matrix(n,c)
        G=E.conj().T@E
        vals,V=np.linalg.eigh(G)
        p=n**4*(n*n-1)
        expect=sorted([0]*6+[2*n**4*(n*n+5)]+[2*p*abs(c)**2]*3+[p*(1+3*abs(c)**4)/2]*2)
        mx=max(mx,normalized_resid(vals,np.asarray(expect)))
        k=9 if c==0 else 6
        if np.sum(vals>1e-10*vals.max())!=12-k:raise ArithmeticError("rank")
        ks[c]=V[:,:k]@V[:,:k].conj().T
        for j in (0,1,2):
            h=np.zeros(12)
            h[2*j:2*j+2]=0.5
            ordering=list(itertools.permutations(range(3)))
            k0=ordering.index(ordering[j][::-1])
            h[2*k0:2*k0+2]=-0.5
            mx=max(mx,np.linalg.norm(G@h-2*p*abs(c)**2*h)/vals.max())
    for c,d in itertools.product(ks,repeat=2):
        target=12*abs(c*c-d*d)**2/((1+3*abs(c)**4)*(1+3*abs(d)**4))
        if (c==0)!=(d==0):target+=3
        mx=max(mx,abs(np.linalg.norm(ks[c]-ks[d],"fro")**2-target))
    if mx>=1e-10:raise ArithmeticError((n,mx))
    print(f"PASS n={n}, {n**8} by 12, 9 parameters, 81 ordered projector pairs, max error {mx:.3e}")
print("Errors use absolute squared-projector-distance differences, relative spectrum")
print("errors and eigenvector residuals divided by the largest Gram eigenvalue.")
