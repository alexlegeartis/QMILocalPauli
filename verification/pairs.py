"""Rigorous outward intervals and exact algebra for the opposite-pair bound."""
import sympy as sp
from itertools import product
from math import comb
from mpmath import iv as V
V.dps=55
f,L,E,S=V.mpf,V.ln,V.exp,V.sqrt
R=sp.Rational
def iv(x):
    y=sp.simplify(x)
    return f(int(y.p))/int(y.q)
def between(x,lo,hi):assert f(lo)<x and x<f(hi),(lo,x,hi)
def show(label,x):print(label,V.nstr(x,20))

# Multiplication matrix, built directly from I,X,Y,Z.
P=[sp.eye(2),sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-sp.I],[sp.I,0]]),sp.diag(1,-1)]
p=R('.8542')
omega=[1-p]+[p/3]*3
B=sp.zeros(4,16)
for a,b,c in product(range(4),repeat=3):
    B[c,4*a+b]=sp.sqrt(omega[a]*omega[b])*sp.trace(P[c]*P[a]*P[b])/2
W=B*B.H
assert W.is_diagonal()
normal=sp.trace(W**8)
root=B.H*W**3*B
assert root*root==B.H*W**7*B
# Reorder the vectorization from ab,cd to ad,bc and trace out bc.
Z=sp.Matrix(16,16,lambda i,j:root[4*(i//4)+j//4,4*(j%4)+i%4])
U=sp.simplify(Z*Z.H/normal)
assert sp.trace(U)==1
assert Z.H*Z==U*normal or sp.simplify(Z.H*Z-U*normal)==sp.zeros(16)
mu=[sum(U[4*a+b,4*a+b] for b in range(4)) for a in range(4)]
assert mu[1:]==[mu[1]]*3
assert all(sum(U[4*b+a,4*b+a] for b in range(4))==mu[a] for a in range(4))
mu0,mu1=map(iv,mu[:2])
between(mu0,'.135','.136')
between(mu1,'.288','.289')
show("mu_0",mu0)
show("mu_1",mu1)
# Bilinear form on the Hermitian matrix units, rows/cols normalized below.
def pair(A,D):
    return sp.simplify(sp.trace(U*sp.kronecker_product(A,D)))
def unit(i,j):
    M=sp.zeros(4)
    M[i,j]=1
    return M
def sym(i,j):
    return [(unit(i,j)+unit(j,i))/sp.sqrt(2),
            sp.I*(unit(i,j)-unit(j,i))/sp.sqrt(2)]
basis=[unit(i,i) for i in range(4)]
for i,j,h in [(1,2,3),(2,3,1),(3,1,2)]:
    basis.extend(sym(0,i)+sym(j,h))
T=sp.Matrix(16,16,lambda i,j:pair(basis[i],basis[j]))
assert T==T.T
H=T[:4,:4]
assert H*sp.ones(4,1)==sp.Matrix(mu)
for i,j in product(range(4),repeat=2):
    if i!=j:assert T[4*i:4*i+4,4*j:4*j+4]==sp.zeros(4)
for i,j in product(range(1,4),repeat=2):
    assert H[0,i]==H[0,1] and H[i,j]==H[1,1 if i==j else 2]
d1=iv((H[1,1]-H[1,2])/mu[1])
d2=iv(H[0,0]/mu[0]+(H[1,1]+2*H[1,2])/mu[1]-1)
between(d1,'.018','.019')
between(d2,'.015','.017')
show("centered diagonal eigenvalues",d1)
show("second centered eigenvalue",d2)
for i in [4,8,12]:
    A=T[i:i+4,i:i+4]
    assert all(A[j,h]==0 for j,h in product(range(4),repeat=2)
               if j!=h and {j,h}!={0,3})
    yy=S(mu0*mu1)
    diag=[iv(A[j,j])/(yy if j<2 else mu1) for j in range(4)]
    off2=iv(A[0,3]**2)/(yy*mu1)
    for value,(lo,hi) in zip(diag,[('-.067','-.066'),('-.019','-.017'),
                                  ('.018','.019'),('.2146','.2148')]):
        between(value,lo,hi)
    between(off2,'.0027','.00276')
    for sign in (-1,1):
        assert (f('.16')+sign*diag[0])*(f('.228')+sign*diag[3])>off2
    if i==4:
        for j,x in enumerate(diag):show("normalized block "+str(j),x)
        show("squared coupling",off2)
assert (R('.16')/R('.228'))**3 * R('.289')/R('.135') < 1
assert (3*R('.019')/R('.228'))**3*(R('.289')/R('.135'))**2<1
assert (R('.019')/R('.228'))**3*(R('.289')/R('.135'))**2<R('.374')**6
assert (3*R('.019')/R('.228'))**3*(R('.289')/R('.135'))**2<R('.42')**3
assert R('.295')**3490 * R('.1665')**2859 > R('.228')**6349
assert R(1,4)*R(3490,6349)+R(1,6)*R(2859,6349)==1-1/R('1.2698')
for r,t in [(4,f('.295')),(6,f('.1665'))]:
    margin=f(1)
    for i in range(1000):
        l=f(i)/1000; d=f(i+1)/1000
        n=1-l*l
        c={2:1-f('.916')*l*l,3:f('.578')*n*S(n)+f('.374')*(3*n*d+f('.42')*d**3)}
        b=1-f('.58')*l*l
        c.update({j:S(b)**j for j in range(4,r+1)})
        P={5:f(0),6:f(1)}
        for j in range(2,r+1):
            P[j]=(comb(r//2,j//2) if j%2==0 else 0)-comb(r,j)*f('.288')*S(t/f('.288'))**j*c[j]
        assert P[2]>0 and P[6]>0
        v=P[4]-P[3]**2/(4*P[2])-P[5]**2/(4*P[6])
        assert v>f('.001')
        if v<margin:margin=v
    show("Quartic slack r="+str(r),margin)
print("All pair and synthesis checks passed.")
