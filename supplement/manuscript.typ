#let ink = rgb("#162735")
#let accent = rgb("#006661")
#let gray = rgb("#4D606B")
#let hair = rgb("#B1C5C7")
#let sans = "Calibri"
#let title = "Singular values of cubic word evaluation in matrix algebra mutations"
#set document(title: title, author: "Keegan Hagerty", description: "Spectra, principal angles and conditioning for the multilinear cubic words of a scalar mutation.", keywords: ("matrix algebras", "polynomial identities", "Livernet–Loday algebras", "principal angles", "quaternions"), date: datetime(year: 2026, month: 12, day: 22))
#set page(paper:"a4", margin:(x:23mm,top:24mm,bottom:23mm), header-ascent: 35%, footer-descent: 38%,
 header: context [
    #set text(font:sans,size:8.6pt,fill:gray)
    #text(fill:accent,weight:"bold",tracking:0.65pt)[#if counter(page).get().first()==1 [RESEARCH PREPRINT] else [K. HAGERTY]]
    #h(1fr) #text(tracking:0.45pt)[CUBIC WORD EVALUATION]
    #v(-0.6pt)
    #line(length:100%,stroke:0.55pt+hair)
 ],
 footer: context [
    #line(length:100%,stroke:0.55pt+hair)
    #v(-0.6pt)
    #set text(font:sans,size:8.8pt,fill:gray)
    Preprint #h(3pt) · #h(3pt) Version 2 #h(3pt) · #h(3pt) 22 December 2026 #h(1fr)
    #text(weight:"bold",fill:accent)[#counter(page).display()]
 ])
#set text(font:"Libertinus Serif",size:12pt,fill:ink,lang:"en")
#set par(justify:true,leading:.63em,spacing:1.04em)
#set heading(numbering:"1")
#show heading.where(level:1): it => block(above:18pt,below:13pt)[
  #set text(size:16.2pt, weight:"bold",fill:ink)
  #if it.numbering!=none {text(fill:accent,counter(heading).display());h(.55em)}
  #it.body
]
#show heading.where(level:2): it => block(above:15pt,below:9pt)[#text(size:12.7pt,weight:"bold",fill:accent,it.body)]
#show link: set text(fill:accent)
#show math.equation.where(block:true): set block(above:11pt,below:11pt)
#let eq(body) = {show math.equation: set math.equation(numbering:"(1)"); body}
#let labeltext(s) = text(weight:"bold",fill:accent,s)
#let qed = box[$square.stroked$]
#let capt(n,body) = block(above:5pt,below:8pt)[
  #set text(size:10.4pt)
  #set par(leading:.46em)
  #labeltext[Figure #n.] #body
]
#let subhead(s) = heading(level:2,numbering:none,s)
#let trc = math.op("tr")
#let ran = math.op("im")
#let homs = math.op("Hom")
#let id = math.op("id")
#let refn(n) = link(label("ref"+str(n)))[\[#n\]]
#align(center)[
  #text(size:22pt,weight:"bold")[Singular values of cubic word evaluation\ in matrix algebra mutations]
  #v(4pt)
  #text(size:14pt)[Keegan Hagerty]
  #v(-2pt)
  #text(font:sans,size:10pt,fill:gray)[First version 19 December 2026 #h(5pt) · #h(5pt) Revised 22 December 2026]
]
#v(3pt)
#block(inset:(x:11pt))[
  #set text(size:11.5pt)
  #set par(leading:.59em)
  #labeltext[Abstract.] We compute the singular values of multilinear cubic word evaluation for the product $x ⋆_c y=1/2 ((1+c)x y + (1-c)y x)$ on complex $n times n$ matrices, $n ≥ 2$. We take the twelve words to be orthonormal and use the Hilbert–Schmidt metric induced by normalized trace. For $c ≠ 0$ the identities are the Livernet–Loday relations at $q=c^(-2)$. A fixed three-dimensional subspace supports the singular value $sqrt(2n^4(n^2-1)) abs(c)$ and joins the limiting kernel at the Jordan product. We determine the principal angles between kernels and the least condition number of a change of word coordinates intertwining two evaluations. At $q=3$ and $q=-3$ the singular spectra agree, yet only the first product permits every right-bracketed word to be expressed in left-bracketed words.
]
= The cubic evaluation map
Three variables give twelve multilinear cubic words. Each of the six orderings admits two bracketings. An identity is a linear combination of words that evaluates to zero for every choice of inputs. How does the space of identities move as the multiplication varies? How quickly do the evaluations that disappear at a commutative product tend to zero?

Let $cal(A)=M_n (CC)$ with $n≥2$ and $⟨X,Y⟩=n^(-1) trc(X^* Y)$. For $c in CC$ put
#eq[$ x ⋆_c y = alpha x y + beta y x, quad alpha=(1+c)/2, quad beta=(1-c)/2. $]
The values $1,0,-1$ give ordinary, Jordan and opposite multiplication, respectively. At zero, commutativity reduces the twelve words to the three cyclic permutations of $(x ⋆_0 y) ⋆_0 z$. This bounds the rank by three but gives no rate of decay.

For each ordering $p=x y z$ let $L_p=(x ⋆_c y) ⋆_c z$ and $R_p=x ⋆_c (y ⋆_c z)$ denote formal words. These symbols form a fixed orthonormal basis of a space $F$. Evaluation defines
$ E_c : F arrow.r.long homs(cal(A)^(⊗ 3),cal(A)), quad K_c=ker E_c. $
The squared Hilbert–Schmidt norm on the target sums squared output norms over all ordered triples of orthonormal basis elements.

#labeltext[Theorem 1.] Put $b=n^4(n^2-1)$ and $g=n^4(n^2+5)$. The eigenvalues of $E_c^* E_c$ are
#eq[$ 2g thick [1], quad 2b abs(c)^2 thick [3], quad b/2 (1+3 abs(c)^4) thick [2], quad 0 thick [6]. $]
Brackets indicate multiplicities, which add at coincidences. The rank is six for $c≠0$ and three at zero. Ordinary trace in place of normalized trace divides the singular values by $n$.

The three singular values that disappear at zero are equal and linear in $abs(c)$. Permuting the variables alone would allow two different rates. Section 4 identifies the three directions and explains why their rates agree.

#pagebreak()
= Prior work and conventions

#subhead[Mutations and cubic identities]
For fixed elements $p,r$ of an associative algebra, the product $x p y-y r x$ defines a mutation. Equation (1) is the scalar case $p=alpha I$ and $r=-beta I$. For $c≠0$ this is the split quasi-associative construction of Bremner, Murakami and Shestakov #refn(1). Their invertible change of multiplication excludes the Jordan midpoint.

Montaner studied identities valid for all mutations #refn(2), and Elduque and Myung developed their structure theory #refn(3). We follow the account of Bremner, Brox and Sánchez-Ortega #refn(4), who treat identities as the kernel of an expansion matrix. In degree three their Theorem 3.2 recovers Montaner’s result that the universal multilinear identities follow from Lie-admissibility. Fixing the algebra and restricting the parameters changes the question.

#align(center)[
#set text(size:10.9pt)
#set table(inset:(x:7pt,y:4.3pt),stroke:none)
#table(columns:(1fr,auto,auto),align:(left,center,left),
 table.hline(stroke:0.65pt+accent),
 [*Identities required to hold for*],[*Dimension*],[*Source*],
 table.hline(stroke:0.45pt+hair),
 [All mutations of all associative algebras over $CC$],[1],[#refn(4), Thm. 3.2],
 [Every $c$ in (1) on a fixed $M_n (CC)$],[4],[Proposition 3],
 [A fixed $c ≠ 0$ on $M_n (CC)$],[6],[Theorem 1],
 [The Jordan product on $M_n (CC)$],[9],[Theorem 1],
 table.hline(stroke:0.65pt+accent)
)]


#subhead[The Livernet–Loday family]
For a formal product $⋆$, write $lr({x,y})=x ⋆ y + y ⋆ x$ and $[x,y]=x ⋆ y-y ⋆ x$. We use unnormalized sums and differences, which scale every term in a polarized cubic identity by the same factor. Livernet and Loday #refn(5) considered the family defined by Jacobi, the Leibniz rule and the relation
$ {{x,y},z}-{x,{y,z}}=q [y,[x,z]]. $
We follow the published account of Markl and Remm #refn(6), Example 3. The parameter $q=0$ gives Poisson algebras, and $q=1$ gives associative algebras. For finite nonzero $q$, their equation (12) recovers an associative multiplication. Its inverse is (1) with $c=1 slash sqrt(q)$ for a chosen square root. The limit at $q=infinity$ imposes $[y,[x,z]]=0$.

Markl and Remm also give a rule expressing each right-bracketed word in terms of left-bracketed words, with an exceptional value at $q=-3$. Bremner and Dotsenko #refn(7) study such rules in their classification of regular parametrized one-relation operads. Section 7 compares the condition number of this rule with the minimum over all word-coordinate changes.

#subhead[What the metric measures]
The algebraic relations above determine a family of subspaces of the twelve-dimensional word space. We compute the spectrum of evaluation, identify a fixed three-plane, and measure the angles and conditioning associated with that family. Lemma 2 shows why passing to any single matrix size $n≥2$ introduces no further cubic identities.

Permuting the variables or reversing a word preserves the chosen inner product on $F$. These symmetries also preserve other inner products. Section 6 exhibits a change of metric that moves the perpendicular pair while leaving the exceptional rewrite parameter fixed.

#pagebreak()
= Expansion and the singular spectrum

Let $V=CC^6$ have orthonormal basis $e_p$ indexed by the six orderings. Write $W e_(x y z)$ for the trilinear map $(x,y,z) arrow.r.bar x y z$, and let $J e_(x y z)=e_(z y x)$. With $bold(1)$ the all-ones vector, define the projections onto constants, reversal-odd vectors and centered reversal-even vectors by
$ P_0=bold(1) bold(1)^* slash 6, quad P_-=(I-J) slash 2, quad P_+=(I+J) slash 2-P_0. $

#labeltext[Lemma 2.] The Gram operator of the ordinary words is $W^* W=g P_0+b(P_- + P_+)$. In particular, $W$ is injective.

_Proof._ Use the orthonormal matrix units $sqrt(n) E_(i j)$. Each ordinary triple product has coefficient $n$ on a matching output unit when the internal indices match. Each column has $n^4$ nonzero entries and squared norm $n^6$.

Reverse the output index pair and regard it as a fourth matrix unit. Each word specifies a cycle through the three input labels and then the output. The column index at a label equals the row index at its successor. For two cycles $sigma,tau$ the free row indices correspond to the cycles of $tau sigma^(-1)$. Distinct four-cycles give a nonidentity even permutation on four letters, hence two cycles. The off-diagonal entries are therefore $n^2 dot n^2=n^4$. The claim follows. #qed

#subhead[Proof of Theorem 1]
Group the two bracketings to identify $F=V ⊕ V$. Write $E_c=W M_c$, where $M_c=(B_L thick B_R)$. With $t=alpha beta$, direct expansion gives
$ B_L e_(x y z)&=alpha^2 e_(x y z) + beta^2 e_(z y x) + t(e_(y x z)+e_(z x y)), \
  B_R e_(x y z)&=alpha^2 e_(x y z) + beta^2 e_(z y x) + t(e_(x z y)+e_(y z x)). $
Define $D e_(x y z)=e_(y x z)+e_(z x y)-e_(x z y)-e_(y z x)$. Taking sums and differences gives
#eq[$ B_L+B_R=2P_0+2c P_- + (1+3c^2)/2 P_+, quad B_L-B_R=t D. $]
We have $J D=D$, $D J=-D$ and $D D^*=12P_+$. Indeed, each column of $D$ is a difference of reversal-pair sums. In the normalized basis of the three pairs the columns are $plus.minus sqrt(2)(e_i-e_j)$, one of each sign for each $i<j$. Their outer products sum to twelve times the projection onto the centered plane.

Put $S=B_L+B_R$ and $T=B_L-B_R$. Since $M_c M_c^*=(S S^*+T T^*) slash 2$, (3) gives
#eq[$ M_c M_c^*=2P_0+2abs(c)^2 P_- + (1+3abs(c)^4)/2 P_+. $]
The last coefficient uses $abs(1+3c^2)^2+3abs(1-c^2)^2=4+12abs(c)^4$. The nonzero squared singular values of $E_c$ are the nonzero eigenvalues of $(W^* W)^(1/2) M_c M_c^* (W^* W)^(1/2)$. Lemma 2 and (4) yield (2). Rescaling the matrix inner product by $n$ divides the coefficients of a trilinear map in the rescaled orthonormal basis by $n$. #qed

#pagebreak()
= Three directions at the Jordan product

Write $overline(p)$ for the reversal of an ordering $p$ and $S_p=L_p+R_p$. For one $p$ per pair, the vectors
#eq[$ h_p=(S_p-S_(overline(p)))/2 $]
span a three-plane $H$ and are orthonormal. For $u=(l+r) slash sqrt(2)$ and $v=(l-r) slash sqrt(2)$ we have
$ M_c (l,r)= ((B_L+B_R)u+t D v)/sqrt(2). $
The space $H$ consists of the pairs with $u$ reversal-odd and $v=0$. Here $M_c$ multiplies $u$ by $sqrt(2)c$. The orthogonal complement of $H$ maps to the reversal-even subspace. By Lemma 2 the two images remain orthogonal after applying $W$, and
#eq[$ E_c^* E_c h = 2b abs(c)^2 h quad (h in H). $]

This three-plane is fixed for all $c$ and $n$, including at crossings. Permuting the variables acts on $H$ with character $(3,-1,0)$ on the identity, a transposition and a three-cycle. Indeed, a transposition fixes one reversal pair with a sign change and exchanges the other two. A three-cycle fixes none. Thus $H$ is the direct sum of the sign and standard representations. Symmetry permits distinct eigenvalues on those summands. Equation (6) forces them to agree.

#subhead[Hamilton’s real form]
For $z,w in CC$, use the representation
$ z+w bold(j) arrow.r.bar mat(z,w; -overline(w),overline(z)), quad bb(H) ⊗_(RR) CC ≅ M_2 (CC). $
The rule $bold(j)z=overline(z)bold(j)$ verifies multiplication. The images of $1,bold(i),bold(j),bold(k)$ are orthonormal for normalized trace and form a complex basis after extension of scalars. For real $c$ the $256 times 12$ evaluation matrix is real in this basis. Complexification preserves its singular values. Here $b=48$ and $g=144$, so for $delta=beta$ we obtain
#eq[$ sigma_H (c)=4sqrt(6) abs(c)=4sqrt(6) abs(1-2delta). $]

#align(center)[#image("spectrum.svg",width:93%,alt:"The constant branch lies above the linear and curved branches. The linear branch falls to zero at the origin and crosses the curved one at absolute c equal to 1 over the square root of 3 and 1.")]
#capt(1)[Quaternion singular values with multiplicities. The nonconstant branches meet at $abs(c)=1 slash sqrt(3)$ and $abs(c)=1$. Six identically zero values are omitted.]

#pagebreak()
= The cubic relations and the moving kernel

#labeltext[Proposition 3.] For $c≠0$, $K_c$ is spanned by all permutations of Jacobi and the two relations
$ [x,{y,z}] &= {[x,y],z}+{y,[x,z]}, \
  {{x,y},z}-{x,{y,z}} &= c^(-2) [y,[x,z]]. $
These are the Livernet–Loday relations at $q=c^(-2)$. Jacobi and Leibniz span the common four-plane. As $c arrow.r 0$, the limit $K_*$ is spanned by Leibniz and all permutations of $[y,[x,z]]=0$. At zero, $K_0=K_* ⊕ H$ orthogonally.

_Proof._ Use the cyclic triples $(x,y,z),(y,z,x),(z,x,y)$, indexed by $i=0,1,2$. For each triple form the four formal vectors
$ A_i={{x,y},z}, quad B_i={[x,y],z}, quad C_i=[{x,y},z], quad N_i=[[x,y],z]. $
Their coefficients are four orthogonal sign patterns on the four words with that inner pair. Different pairs have disjoint supports. Dividing all twelve vectors by two gives an orthonormal basis.

Under evaluation the symmetric operation is $x y + y x$ and the bracket is $c(x y-y x)$. Jacobi and the derivation property give four fixed relations. These are $sum_i N_i$ and the three cyclic shifts of $-C_1-B_0+B_2$. Each shift has its own $C$ coordinate, while Jacobi uses only $N$ coordinates.

Set $X_i=A_i-A_(i+1)$ and $G_i=N_(i+2)=[y,[x,z]]$ in each cyclic order. The ordinary expansion of $X_i$ is $y x z+z x y-x z y-y z x$, and that of $G_i$ is $c^2$ times this expression. Let $U$ be the plane of triples in $CC^3$ with sum zero. For $u in U$ set $X(u)=sum_i u_i X_i$ and $G(u)=sum_i u_i G_i$. Their images are mutually orthogonal and perpendicular to the fixed relations. Since $sum_i abs(u_i-u_(i+1))^2=3 norm(u)^2$ on $U$, we have
$ norm(X(u))^2=12 norm(u)^2, quad norm(G(u))^2=4 norm(u)^2. $
Hence $X(u)-q G(u)$ contributes two independent directions. By Theorem 1 this exhausts the kernel. Multiplying by $c^2$ and letting $c arrow.r 0$ gives the limiting plane $G(U)$. Together with Jacobi this fills the $N$ coordinates. At zero the nine $B,C,N$ coordinates vanish under evaluation and span exactly the cubic consequences of commutativity, since all contain a bracket and the kernel has dimension nine. The space $H$ lies in $K_0$ by (6) and is perpendicular to $K_c$ for $c≠0$, hence to $K_*$. Dimensions give the asserted sum. #qed

#labeltext[Theorem 4.] For $c,d≠0$ the six principal angles between $K_c$ and $K_d$ are $0,0,0,0,theta,theta$, where $0≤theta≤pi slash 2$ and
#eq[$ sin^2 theta = (3abs(c^2-d^2)^2)/((1+3abs(c)^4)(1+3abs(d)^4)). $]
_Proof._ In the two orthonormal copies of $U$ given by $X slash sqrt(12)$ and $G slash 2$, the moving part of $K_c$ has coordinates
#eq[$ (a,eta)=(-sqrt(3)c^2 u,u), quad u in U. $]
For each vector of an orthonormal basis of $U$, the absolute determinant of the corresponding two unit line generators gives $sin theta$. This proves (8) and the double multiplicity. #qed

#pagebreak()
= Angles between the relation spaces

Write $cal(R)_q=K_c$ for $q=c^(-2)$ and $cal(R)_infinity=K_*$. Define $cal(R)_0$ to be the Poisson relations. These subscripts index the Livernet–Loday parameter. In particular, $cal(R)_0$ is the six-plane obtained as $abs(c) arrow.r infinity$, whereas $K_0$ is the nine-dimensional Jordan kernel.

#labeltext[Corollary 5.] The two varying angles between $cal(R)_q$ and $cal(R)_r$ have common value $theta$, with
$ cos theta = abs(3 + overline(q) r)/sqrt((3+abs(q)^2)(3+abs(r)^2)). $
At infinity use continuity. The angle $psi$ from $K_c$ to $K_*$ satisfies $tan psi=sqrt(3)abs(c)^2=sqrt(3) slash abs(q)$ for $c≠0$. For real $q$ put $phi_q=arg(q+upright(i)sqrt(3))$ modulo $pi$ and set $phi_infinity=0$. For two real parameters the principal angle is
$ theta=arccos abs(cos(phi_q-phi_r)). $

_Proof._ Rotating the two coordinates in (9) by a quarter turn gives two copies of the line spanned by $(q,sqrt(3))$. Its limits at zero and infinity give $X(U)$ and $G(U)$, respectively, in the original coordinates. The absolute Hermitian inner product of two unit generators gives the cosine. Real lines are unoriented, so the smaller angle applies. #qed

#grid(columns:(47%,1fr),gutter:12pt,align:horizon,
  image("angles.svg",width:98%,alt:"Unoriented lines for q equal to infinity, 3, 1, 0, −1 and −3, at thirty-degree intervals."),
  [
    #set text(size:10.9pt)
    #set table(stroke:none,inset:(x:4pt,y:4.6pt))
    #table(columns:(1fr,auto,auto),align:(left,center,right),
       table.hline(stroke:0.75pt+accent),
       [*Relation space*],[$q$],[$phi_q$],
       table.hline(stroke:0.45pt+hair),
       [Limit $K_*$],[$infinity$],[$0°$],
       [Regular example],[$3$],[$30°$],
       [Associative],[$1$],[$60°$],
       [Poisson],[$0$],[$90°$],
       [Regular example],[$-1$],[$-60°$],
       [Exceptional rewrite],[$-3$],[$-30°$],
       table.hline(stroke:0.75pt+accent),
    )
  ])
#capt(2)[The real family in either moving plane. The associative line makes angles of $30°$ with the Poisson line and $60°$ with the limit. The line at $q=-3$ is perpendicular to the associative line.]

#subhead[The metric and the limiting kernel]
The condition for perpendicularity depends on the word metric. Multiply the squared norm on the span of $N_0,N_1,N_2$ by $lambda>0$ and keep the orthogonal complement unchanged. Permutations and reversal still act by isometries. Proposition 3 gives the new condition $3+lambda overline(q) r=0$. Thus the perpendicular partner of $q=1$ moves to $-3 slash lambda$, while the algebraic rewrite still fails at $-3$.

Let $Pi_c$ project orthogonally onto $K_c$ in the original metric. For real $c≠0$, the two varying angles each contribute $2sin^2 theta$ to the squared Frobenius distance. Hence
$ norm(Pi_c-Pi_1)_F^2= (3(1-c^2)^2)/(1+3c^4) arrow.r 3 quad "as" quad c arrow.r 0. $
At zero, $H$ adds three orthogonal directions, so $norm(Pi_0-Pi_1)_F^2=6$.

#pagebreak()
= Two costs of changing coordinates

For any invertible linear map $A$ write $kappa_2 (A)=norm(A)_2 norm(A^(-1))_2$. We first allow arbitrary changes of coordinates on all twelve words. We then fix the two bracketings and ask for a rewrite between their six-dimensional coordinate spaces.

#subhead[Intertwining two evaluations]
#labeltext[Theorem 6.] For $c,d≠0$, put
$ R=lr({1, abs(d)/abs(c), sqrt((1+3abs(d)^4)/(1+3abs(c)^4))}). $
Among invertible linear endomorphisms $A$ of $F$, the optimal condition number is
#eq[$ min_(E_c A = E_d) kappa_2 (A) = (max R)/(min R). $]

_Proof._ By injectivity of $W$, the constraint is equivalent to $A^* M_c^*=M_d^*$. This fixes $A^*$ on $ran M_c^*$ by sending $M_c^* x$ to $M_d^* x$. By (4), the three orthogonal blocks in $V$ have mutually orthogonal images under each adjoint. The forced map scales lengths on these images by the three ratios in $R$. Its largest and smallest stretches give the lower bound in (10).

Extend the map by an isometry from $ker M_c$ onto $ker M_d$, the respective orthogonal complements. The extension is invertible and adds only unit singular values. Since $1 in R$, it attains the bound. #qed

The constraint keeps the input and output factors fixed, but $A$ may mix the two bracketings. Mapping one kernel to the other alone would always admit a unitary solution.

For $d=1$ and $0<abs(c)≤1 slash sqrt(3)$ the minimum is $1 slash abs(c)$. Indeed, the third ratio is $2 slash sqrt(1+3abs(c)^4)$, between one and $1 slash abs(c)$ on this interval. This cost is reciprocal to the normalized singular value $sigma_H (c) slash sigma_H (1)$.

#subhead[Rewriting one bracketing in the other]
#labeltext[Proposition 7.] Let $q=c^(-2)$ for $c≠0$ and let $theta$ be the repeated angle from $cal(R)_q$ to the associative relations $cal(R)_1$. A right-to-left rewrite satisfies $B_L T_q=B_R$. For $q≠-3$ it exists uniquely and
#eq[$ T_q= I- (q-1)/(q+3) D, quad norm(T_q-I)_2=2 tan theta, quad kappa_2 (T_q)=(sec theta + tan theta)^2. $]
At $q=-3$ each bracketing has rank four and their joint rank is six. A full rewrite in either direction is impossible.

_Proof._ In the order $P_0 V,P_- V,P_+ V$, (3) makes $B_L$ and $B_R$ triangular with diagonal scalars $1,c,(1+3c^2) slash 4$ of multiplicities $1,3,2$. The only off-diagonal term maps odd to centered even. This gives the ranks. Since $B_L D=((q+3) slash (4q))D$ and $B_L-B_R=((q-1) slash (4q))D$, we obtain the rewrite of Markl and Remm #refn(6) in column coordinates.

Corollary 5 gives $tan theta=sqrt(3)abs(q-1) slash abs(q+3)$. The two nonzero singular values of $D$ are $sqrt(12)$, so the norm formula follows. The ranges of $D$ and $D^*$ are orthogonal. Pairing their singular vectors gives two shears of off-diagonal magnitude $2tan theta$ and a two-dimensional identity. A shear of magnitude $s$ has singular values $sqrt(1+s^2 slash 4)±s slash 2$ by its Gram matrix. Here they are $sec theta ± tan theta$, whose ratio gives (11). #qed

#pagebreak()
= Equal spectra and different rewrites

The trace of $E_c^*E_c$ in (2) is strictly increasing in $abs(c)$, so the singular spectrum determines the radius. On the real axis it therefore determines the kernel. For $abs(c)=abs(d)=r>0$, equation (8) is maximized when $d^2=-c^2$, giving
$ max sin^2 theta=(12 r^4)/(1+3r^4)^2. $
This equals one exactly at $r=3^(-1/4)$. There, $c=r$ and $d=upright(i)r$ give identical spectra and perpendicular moving lines, represented in (9) by $(-1,1)$ and $(1,1)$.

Rewriting distinguishes another pair with equal spectra. Take $c=1 slash sqrt(3)$ and $d=upright(i) slash sqrt(3)$. The spectra coincide, and the construction in Theorem 6 gives a unitary change of the twelve coordinates. The repeated angle between the relation spaces is $60°$. The ranks for each bracketing differ.

#align(center)[
#set text(size:10.8pt)
#set table(inset:(x:9pt,y:5pt),stroke:none)
#table(columns:5,align:(center,center,center,center,left),
 table.hline(stroke:0.7pt+accent),
 [*Parameter*],[*Left rank*],[*Right rank*],[*Joint rank*],[*Right-to-left rewrite*],
 table.hline(stroke:0.45pt+hair),
 [$q=3$],[6],[6],[6],[Unique, $kappa_2 (T_3)=3$],
 [$q=-3$],[4],[4],[6],[Impossible],
 table.hline(stroke:0.7pt+accent)
)]
At $q=-3$ a single cubic identity still generates the relations under permutation. The formal substitution $x compose y=({x,y}+c^(-1)[x,y]) slash 2$ rescales each skew operation by $1 slash c$ and is invertible. It evaluates to ordinary multiplication and takes the six independent associator permutations to six independent identities spanning the kernel. The obstruction concerns solving for one bracketing.

#subhead[Verification and contributions]
#block[
#set text(size:10.6pt)
#set par(leading:.49em,spacing:.85em)
We checked the polynomial coefficients and ranks in polarized coordinates using exact arithmetic. Direct matrix-unit evaluation, Hamilton multiplication and numerical tests of the angles and condition numbers supplement the proofs. This version has not received independent human review.

Keegan Hagerty directed the project and proposed the matrix comparison. Earlier calculations involved ChatGPT, Codex and Claude. Claude (Fable 5.2) identified the link between cyclic associators and Jacobi. Claude (Opus 5.6) drafted the revised opening, prior work, kernel identification and angular formulation. Astra (ChatGPT, OpenAI) developed the spectral derivation and rewrite conditioning analysis, revised the proofs, ran the checks and prepared this version.
]
#subhead[References]
#let entry(i,body)=block(above:4.4pt,below:4.4pt)[#set text(size:9.75pt)
#set par(leading:.44em,justify:false)
#grid(columns:(21pt,1fr),[#text(fill:accent,weight:"bold")[\[#i\]]],body)]
#entry(1)[M. R. Bremner, L. I. Murakami and I. P. Shestakov. Nonassociative algebras. In L. Hogben (ed.), _Handbook of Linear Algebra_, 1st ed., Chapman & Hall/CRC, 2007, ch. 69, §69.6, Example 3.] <ref1>
#entry(2)[F. Montaner. #link("https://doi.org/10.1080/00927879208824331")[Identities in mutations of associative algebras]. _Comm. Algebra_ *20* (1992), 55–67.] <ref2>
#entry(3)[A. Elduque and H. C. Myung. #link("https://doi.org/10.1007/978-94-015-8279-7")[_Mutations of Alternative Algebras_]. Mathematics and Its Applications *278*, Kluwer, 1994.] <ref3>
#entry(4)[M. R. Bremner, J. Brox and J. Sánchez-Ortega. #link("https://doi.org/10.1007/s00025-023-01986-4")[Higher polynomial identities for mutations of associative algebras]. _Results Math._ *78* (2023), 237. #link("https://arxiv.org/abs/1812.05481")[arXiv:1812.05481], Thm. 3.2.] <ref4>
#entry(5)[M. Livernet and J.-L. Loday. _The Poisson operad as a limit of associative operads_. Unpublished preprint, March 1998, cited in \[6\], ref. 15.] <ref5>
#entry(6)[M. Markl and E. Remm. #link("https://doi.org/10.1016/j.jalgebra.2005.09.018")[Algebras with one operation including Poisson and other Lie-admissible algebras]. _J. Algebra_ *299* (2006), 171–189. Example and equation numbers follow #link("https://arxiv.org/abs/math/0412206")[arXiv:math/0412206].] <ref6>
#entry(7)[M. Bremner and V. Dotsenko. #link("https://doi.org/10.4153/CJM-2017-018-3")[Classification of regular parametrized one-relation operads]. _Canad. J. Math._ *69* (2017), 992–1035. #link("https://arxiv.org/abs/1507.06372")[arXiv:1507.06372], Thm. 7.1.] <ref7>
