"""Independent checks for the cubic word review. Python 3.10+ and NumPy.
Run with python check_cubic.py. No files are read or written by this script.
Formal checks use Python integers and rational elimination. Subsequent tests
use dense, direct trilinear evaluation, with no previous verifier as input.
"""
from fractions import Fraction
from itertools import permutations
from math import sqrt
import json
import platform
import numpy as np

P = list(permutations(range(3)))
I = np.eye(6, dtype=object)
J = I[:, [P.index(p[::-1]) for p in P]]
ones = np.ones((6,6), dtype=object)
PP6 = 3*(I+J)-ones              # six times centered even projector
PM2 = I-J
V = np.eye(12, dtype=object)
L, R = V[:,:6], V[:,6:]
M1 = np.hstack((I,I))
cyc = P[0], (1,2,0), (2,0,1)

def exact(lhs, rhs, what):
    if not np.all(lhs == rhs):
        raise ArithmeticError(what)

def rank(A):
    rows = [list(map(Fraction, row)) for row in A.tolist()]
    i = 0
    for j in range(A.shape[1]):
        k = next((a for a in range(i,len(rows)) if rows[a][j]),None)
        if k is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        for a in range(i+1,len(rows)):
            scale = rows[a][j]/rows[i][j]
            rows[a] = [v-scale*w for v,w in zip(rows[a],rows[i])]
        i += 1
    return i

def polar(si,so):
    # For a cyclic triple, combine the four choices of inner and outer order.
    def col(x,y,z):
        return (L[:,P.index((x,y,z))]+si*L[:,P.index((y,x,z))]
                +so*R[:,P.index((z,x,y))]+si*so*R[:,P.index((z,y,x))])
    return np.stack([col(*p) for p in cyc],axis=1)

S,B,C,N = [polar(si,so) for si,so in [(1,1),(-1,1),(1,-1),(-1,-1)]]
F = S - np.roll(S,-1,axis=1)
G = np.roll(N,1,axis=1)
Leib = -np.roll(C,-1,axis=1)-B+np.roll(B,1,axis=1)
common = np.column_stack((Leib,N.sum(axis=1)))
limit = np.hstack((Leib,N))
H2 = np.column_stack([(L+R)[:,i]-(L+R)[:,P.index(p[::-1])]
                      for i,p in enumerate(P) if p<p[::-1]])
Z = np.array([[1,0],[-1,1],[0,-1]],dtype=object)
Y = [S,np.column_stack((B,C)),N]
X = [M1@a@a.T for a in Y]  # coefficients of 4 M_c in ascending order
D = X[0][:,:6]-X[0][:,6:]

def exact_checks():
    O = np.column_stack(Y)
    exact(O.T@O,4*V,"polarized orthogonality")
    exact(H2.T@H2,4*np.eye(3,dtype=object),"H orthogonality")
    exact(limit.T@H2,0,"limiting six-plane perpendicular to H")
    exact(F.T@G,0,"perpendicular pencils")
    exact(common.T@np.column_stack((F@Z,G@Z)),0,"fixed versus moving")
    exact(Z.T@F.T@F@Z,12*Z.T@Z,"first plane metric")
    exact(Z.T@G.T@G@Z,4*Z.T@Z,"fourth plane metric")
    for a,t in [(common,4),(limit,6),(np.column_stack((limit,H2)),9),
                (np.column_stack((B,C,N)),9),(np.column_stack((common,F)),6),
                (np.column_stack((common,F@Z,G@Z)),8)]:
        exact(rank(a),t,"rational rank")
    for i in range(3):
        exact(X[i]@common,0,"fixed identities")
        for j in range(3):
            if i!=j:
                exact(X[i]@X[j].T,0,"cross terms")
        exact(X[i].T@X[i]@H2,32*H2 if i==1 else 0,"fixed right subspace")
    for k in range(5):  # coefficients of 4 M_c (c^2 F - G)
        diff = np.zeros((6,3),dtype=object)
        if k>=2: diff += X[k-2]@F
        if k<=2: diff -= X[k]@G
        exact(diff,0,"pencil coefficient")
    exact(X[0]@np.column_stack((B,C,N)),0,"Jordan relations")
    exact(rank(X[0]),3,"Jordan rank")
    exact(6*X[0]@X[0].T,32*ones+8*PP6,"zero bracket Gram")
    exact(X[1]@X[1].T,16*PM2,"one bracket Gram")
    exact(X[2]@X[2].T,4*PP6,"two bracket Gram")
    exact(D@D,0,"D nilpotent")
    exact(D@D.T,2*PP6,"D singular values")
    for a,l,r in zip(X,[1,0,3],[1,0,-1]):
        exact(a[:,:6]@D,l*D,"4 B_L D")
        exact(a[:,:6]-a[:,6:],r*D,"4 (B_L - B_R)")
    special = np.column_stack((common,F@Z+3*G@Z))
    exact(rank(special),6,"exceptional kernel")
    exact(rank(special[:6,:]),4,"exceptional projection L")
    exact(rank(special[6:,:]),4,"exceptional projection R")
    exact((F@Z-G@Z).T@(F@Z+3*G@Z),0,"orthogonal to moving associative relations")
    exact(rank(np.column_stack((common,F@Z-3*G@Z))[:6,:]),6,"q=3 projection")
    # Metric counterexample. Give double brackets weight 3 in squared norm.
    metric4 = 4*V + 2*N@N.T
    rev = np.block([[I*0,J],[J,I*0]])
    exact(rev.T@metric4@rev,metric4,"reversal still an isometry")
    for p in P:
        relabel = [P.index(tuple(p[i] for i in a)) for a in P]
        perm = V[:,relabel + [a+6 for a in relabel]]
        exact(perm.T@metric4@perm,metric4,"variable permutation still an isometry")
    exact((F@Z-G@Z).T@metric4@(F@Z+G@Z),0,"perpendicular at -1 with weight 3")
    exact(rank((F@Z-G@Z).T@metric4@(F@Z+3*G@Z)),2,"no longer perpendicular at -3")
    exact(rank(np.column_stack((common,F@Z+G@Z))[:6,:]),6,"rewrite still possible at -1")
    return "PASS"

def ev(n,c):
    # The normalized matrix units are sqrt(n) E_ij. Compute on all triples.
    a=np.eye(n*n).reshape(n*n,n,n)*sqrt(n)
    x,y,z = a[:,None,None],a[None,:,None],a[None,None,:]
    def mul(x,y):
        return ((1+c)*(x@y)+(1-c)*(y@x))/2
    block = []
    for left in [True,False]:
        for i,j,k in P:
            u,v,w = [(x,y,z)[t] for t in (i,j,k)]
            val = mul(mul(u,v),w) if left else mul(u,mul(v,w))
            block.append(val.ravel()/sqrt(n))
    return np.column_stack(block)

def quat(c):
    # Hamilton multiplication on the real basis (1,i,j,k).
    a=np.eye(4)
    def mul(u,v):
        s,t=u[0],v[0]
        return np.r_[s*t-u[1:]@v[1:],s*v[1:]+t*u[1:]+c*np.cross(u[1:],v[1:])]
    out=[]
    for left in [True,False]:
        for i,j,k in P:
            col=[]
            for inds in np.ndindex(4,4,4):
                u,v,w = [a[inds[t]] for t in (i,j,k)]
                col.extend(mul(mul(u,v),w) if left else mul(u,mul(v,w)))
            out.append(col)
    return np.array(out).T

def arr(a): return np.asarray(a,dtype=complex)
def sv(a): return np.linalg.svd(a,compute_uv=False)
def basis(a):
    u,s,_ = np.linalg.svd(arr(a),full_matrices=False)
    return u[:,s>1e-9]
def ker(a):
    _,s,vh=np.linalg.svd(a,full_matrices=False)
    return vh[s<1e-9].conj().T
def proj(a): return a@a.conj().T
def deg(k,h):
    cos=sv(k.conj().T@h)
    return np.degrees(np.arccos(np.clip(cos[-2:],0,1))).round(7).tolist()
errors={}
def check(key,actual,target):
    err=float(np.max(np.abs(actual-target)) / max(1.0,float(np.max(np.abs(target)))))
    if not err<2e-10:
        raise ArithmeticError((key,err))
    errors[key]=max(errors.get(key,0.0),err)

def run():
    proof=exact_checks()
    r=3**(-0.25)
    cs=[0,1,-1,1/sqrt(3),1j/sqrt(3),r,1j*r,0.1,-0.4,1.2+0.6j,
        -0.8j,2,0.2+0.3j,1j/sqrt(3.001)]
    mats={}; ks={}; rewrite=0; difficult=[]
    for n in [2,3]:
        b=n**4*(n*n-1); g=n**4*(n*n+5)
        W=ev(n,1)[:,:6]
        check("ordinary Gram", W.T@W,b*arr(I)+n**4*arr(ones))
        for c in cs:
            a=ev(n,c)
            h=arr(H2)/2
            k=ker(a)
            target=sorted([2*g]+[2*b*abs(c)**2]*3+[b*(1+3*abs(c)**4)/2]*2+[0]*6)
            check("squared spectrum",sv(a)[::-1]**2,np.array(target))
            check("fixed H",a.conj().T@a@h,2*b*abs(c)**2*h)
            check("all 144 Gram entries",a.conj().T@a,
                  proj((W@sum(c**i*arr(v) for i,v in enumerate(X))/4).conj().T))
            if n==2:
                mats[c]=a; ks[c]=k
                if np.isreal(c):
                    qev=quat(float(np.real(c)))
                    check("Hamilton all 144 Gram entries",qev.T@qev,a.T@a)
            if c==0:
                check("Jordan kernel",proj(k),proj(basis(np.column_stack((limit,H2)))))
                continue
            q=1/c**2
            rel=np.column_stack((arr(common),arr(F)-q*arr(G)))
            check("Livernet-Loday kernel",proj(k),proj(basis(rel)))
            # One orbit generator: associator of the product with skew
            # part rescaled by 1/c. Each column denotes a permutation.
            A=sum((1/c)**i*arr(y@y.T)/4 for i,y in enumerate(Y))
            check("associator orbit",proj(basis(A@arr(L-R))),proj(k))
            al,ar=a[:,:6],a[:,6:]
            if abs(q+3)<1e-10:
                if [np.linalg.matrix_rank(t,tol=1e-9) for t in (al,ar,a)]!=[4,4,6]:
                    raise ArithmeticError("loss of rewrite")
                continue
            T=np.linalg.lstsq(al,ar,rcond=None)[0]
            check("rewrite residual",al@T,ar)
            check("rewrite matrix",T,arr(I)-(q-1)/(q+3)*arr(D))
            tangent=sqrt(3)*abs(q-1)/abs(q+3)
            check("rewrite norm",sv(T-arr(I))[0],2*tangent)
            # Avoid subtractive loss in the smallest singular value near the pole.
            Ti=np.linalg.lstsq(ar,al,rcond=None)[0]
            check("reverse rewrite",ar@Ti,al)
            expected=(np.hypot(1,tangent)+tangent)**2
            check("rewrite condition via forward and reverse norms",sv(T)[0]*sv(Ti)[0],expected)
            raw=float(np.linalg.cond(T))
            if expected>1e6:
                difficult.append(dict(n=n,q=float(q.real),expected=float(expected),
                    direct_SVD_condition=raw,raw_relative_error=abs(raw/expected-1),
                    two_solve_relative_error=float(abs(sv(T)[0]*sv(Ti)[0]/expected-1))))
            else:
                check("rewrite condition via SVD away from pole",raw,expected)
            rewrite+=1
    star=basis(limit)
    poisson=basis(np.column_stack((common,F)))
    for c in cs:
        if c==0: continue
        for d in cs:
            if d==0: continue
            a,b=mats[c],mats[d]
            k,h=ks[c],ks[d]
            cos=abs(1+3*np.conj(c)**2*d**2)/sqrt((1+3*abs(c)**4)*(1+3*abs(d)**4))
            check("principal cosines",sv(k.conj().T@h),np.array([1]*4+[cos]*2))
            # Construct the minimizer using only direct input matrices.
            opt=np.linalg.pinv(a)@b+k@h.conj().T
            Rset=[1,abs(d/c),sqrt((1+3*abs(d)**4)/(1+3*abs(c)**4))]
            check("coordinate map residual",a@opt,b)
            check("coordinate minimum attained",np.linalg.cond(opt),max(Rset)/min(Rset))
        check("angles with Jordan",sv(ks[c].conj().T@ks[0]),
              np.array([1]*4+[1/sqrt(1+3*abs(c)**4)]*2))
    check("Jordan jump",np.linalg.norm(proj(ks[0])-proj(ks[1]))**2,6.0)
    check("limit distance",np.linalg.norm(proj(star)-proj(ks[1]))**2,3.0)
    check("same spectrum q=+3 and -3",sv(mats[cs[3]]),sv(mats[cs[4]]))
    return dict(status="PASS",python=platform.python_version(),numpy=np.__version__,
        exact_coefficient_and_rank_checks=proof,
        input_order="lexicographic permutations of xyz, L then R",
        matrix_sizes=[2,3],parameters=[str(c) for c in cs],
        direct_evaluations=2*len(cs),hamilton_evaluations=sum(bool(np.isreal(c)) for c in cs),
        ordered_nonzero_pairs_n2=(len(cs)-1)**2,successful_rewrites=rewrite,
        last_two_angles_degrees={"associative vs Poisson":deg(ks[1],poisson),
            "associative vs limit":deg(ks[1],star),"associative vs q=-3":deg(ks[1],ks[cs[4]]),
            "q=+3 vs q=-3":deg(ks[cs[3]],ks[cs[4]]),
            "same spectrum orthogonal example":deg(ks[r],ks[1j*r]),
            "q=-1 vs q=1":deg(basis(np.column_stack((common,F+G))),ks[1])},
        ranks_L_R_full={str(q):[int(np.linalg.matrix_rank(t,tol=1e-9)) for t in
                               (mats[c][:,:6],mats[c][:,6:],mats[c])]
                               for q,c in [(3,cs[3]),(-3,cs[4])]},
        near_pole_diagnostics=difficult,
        tolerance=2e-10,maximum_errors_scaled_by_max_of_one_and_largest_target_entry=errors)

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
