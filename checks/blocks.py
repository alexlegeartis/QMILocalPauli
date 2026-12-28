#!/usr/bin/env python3
"""Exact arithmetic checks for the block bounds in Appendix A.
Python 3.10+ and SymPy. Run python3 -B blocks.py with assertions enabled.
No solver, data, random draws or network needed.
"""
from itertools import product
from math import isqrt
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
Q, eye, diag = sp.Rational, sp.eye, sp.diag
sqrt, tr = sp.sqrt, sp.trace

def eq(X, Y):
    assert (X-Y).applyfunc(sp.simplify).is_zero_matrix

def scalar(x):
    return sp.simplify(sp.expand(x))

def check_edge():
    f = (sp.log(2)+sp.digamma(Q(5,2))-sp.digamma(4))/sp.log(2)
    assert scalar(f - Q(5,6)/sp.log(2)+1)==0
    # atanh series for ln(2), with geometric majorant
    t=Q(1,3)
    v=sum(2*t**(2*i+1)/(2*i+1) for i in range(14))
    assert Q('0.20224586740') < Q(5,6)/(v+2*t**29/29/(1-t*t))-1
    assert Q(5,6)/v-1 < Q('0.20224586741')
    print("Gap endpoint", sp.N(f,14), "bits")


def check_sign_projectors(C, r, s, t, p, obs):
    # Work in the U eigenbasis, with V=X and W=Y in this frame.
    # Construct every sign projector and both quadratures of every flip.
    # This calculation never uses the analytic phase cancellation.
    X=sp.Matrix([[0,1],[1,0]])
    Y=sp.Matrix([[0,-sp.I],[sp.I,0]])
    U=diag(1,-1)
    axes=[U/sqrt(3)+u*X/sqrt(2)+v*Y/sqrt(6)
          for u,v in [(1,1),(-1,1),(0,-2)]]
    for A in axes: eq(A*A,eye(2))
    eq(axes[0]*axes[1],sp.I*axes[2])
    E={(a,j):((eye(2)+(-1)**j*axes[a])/2).applyfunc(scalar)
       for a,j in product(range(3),range(2))}
    bits=[tuple((i>>k)&1 for k in range(3)) for i in range(8)]
    flips=[]
    for sites in [(0,1),(0,2),(1,2)]:
        flips.extend([(sites,(0,1),False,r),(sites,(0,1),True,s)])
    for x in [(1,0,0),(0,1,0),(0,0,1)]:
        flips.append(((0,1,2),x,False,Q(t,3)))
    for setting in product(range(3),repeat=3):
        records=[[E[a,j] for a,j in zip(setting,z)] for z in bits]
        probs=[scalar(sum(sp.prod(M[i,i] for M in row) for i in range(2))/2)
               for row in records]
        eq(diag(*probs),p)
        single=[[scalar(tr(M*U)) for M in row] for row in records]
        D=sp.Matrix([[sp.prod(q for q,j in zip(row,J) if j)
                      for J in bits] for row in single])
        raw=D*C*D.T
        for sites,x,extra,weight in flips:
            kr=[]
            ki=[]
            for row,diagonal in zip(records,single):
                a=sp.prod(row[k][1-j,j] for k,j in zip(sites,x))
                if extra:
                    a*=sp.prod(q for j,q in enumerate(diagonal) if j not in sites)
                re,im=sp.expand(a).as_real_imag()
                kr.append(re)
                ki.append(im)
            kr,ki=sp.Matrix(kr),sp.Matrix(ki)
            raw+=2**len(sites)*weight*(kr*kr.T+ki*ki.T)
        eq(raw,64*obs)
    print("Three-site projector check passed for all 27 settings.")

def check_three():
    # Order of the Pauli masks is 0,1,2,3,4,5,6,7 in binary.
    a,b,c,f,e,g,h,r,s,t = 3091,12116,47508,13767,17746,74726,369981,38964,8553,288621
    assert a*c-b*b==49772 and (e+2*f)*h-3*g*g==814452 and e>f>0
    singles=[1,2,4]
    pairs=[3,5,6]
    C=sp.zeros(8)
    C[0,0]=a
    C[7,7]=h
    for i in pairs:
        C[0,i]=C[i,0]=b
        for j in pairs: C[i,j]=c
    for i in singles:
        C[7,i]=C[i,7]=g
        for j in singles: C[i,j]=e if i==j else f
    # Each covariance is PSD by the two determinant checks and e-f>0.
    # Check row variances at all eight U eigenstrings.
    vplus=a+6*b+9*c+3*e+6*f+6*g+h
    vminus=a-2*b+c+3*e-2*f-2*g+h+4*(r+s)+4*Q(t,3)
    assert (vplus,vminus)==(1457536,847496)
    def parity(i,j):
        return (-1)**(int(i&j).bit_count())
    F=sp.Matrix(8,8,parity)
    eq(F.T*F,8*eye(8))
    # A sign string indexed by i has a minus at each set bit.
    for i in range(8):
        v=(F[i,:]*C*F[i,:].T)[0]
        for j in pairs:
            if (i&j).bit_count()==1:v+=2*(r+s)
        if i not in (0,7):v+=4*Q(t,3)
        assert v==(vplus if i in (0,7) else vminus)
    # Derive the covariance on compatible measured words.
    # A flip on L uses two quadratures. For each local axis the
    # squared overlap of +U and -U with a sign projector is 1/6.
    for l in [2,3]:
        assert 2*2**(l-1)*Q(1,6)**l==Q(1,3)**l
    M=C.copy()
    for j in pairs:M[j,j]+=r
    M[7,7]+=3*s+t
    d=diag(*[3**i.bit_count() for i in range(8)])
    rootinv=diag(*[1/sqrt(d[i,i]) for i in range(8)])
    p=diag(*[Q(1,4) if i in (0,7) else Q(1,12) for i in range(8)])
    P=F.T*p*F
    eq(P,sp.Matrix(8,8,lambda i,j: [1,0,Q(1,3),0][int(i^j).bit_count()]))
    L=(rootinv*P.inv()*rootinv).applyfunc(scalar)
    mu=scalar(tr(M*L*M*L))
    obs=(F*rootinv*M*rootinv*F.T/64).applyfunc(scalar)
    assert scalar(tr(obs*p.inv()*obs*p.inv()))==mu
    assert mu==Q(7270060757,8)
    assert tr(d*P*d*P)==1120
    assert (vplus+3*vminus)/4==1000006
    check_sign_projectors(C,r,s,t,p,obs)
    unit=10**14
    lo=Q(isqrt(vplus*unit**2)+3*isqrt(int(vminus)*unit**2),4*unit)
    hi=lo+Q(1,unit)
    assert lo**4>mu*Q(10217762,10**6)**3
    assert hi**4<mu*Q(10217763,10**6)**3
    print("Three-site sector variances",vplus,vminus)
    print("Three-site raw squared Fisher norm",mu)
    print("Certified 10.217762 < (Z^4/mu)^(1/3) < 10.217763")
    # Independent single-block check of the upper envelope.
    assert (Q(10217763,10**6))**3<1120
    # Compare the two block norms entering the marginal mixture.
    z=(sqrt(vplus)+3*sqrt(vminus))/4
    s2=scalar((sqrt(vplus)-sqrt(vminus))/(4*z))
    assert 1000*(1+3*s2**2/25)<1120
    assert Q(1457536,1)>vminus>0

def check_one_two():
    I=eye(2)
    X=sp.Matrix([[0,1],[1,0]])
    Y=sp.Matrix([[0,-sp.I],[sp.I,0]])
    Z=diag(1,-1)
    U=(X+Y+Z)/sqrt(3)
    V=(X-Y)/sqrt(2)
    W=(X+Y-2*Z)/sqrt(6)
    eq(U*V,sp.I*W)
    kron=sp.kronecker_product
    for a in [X,Y,Z]:
        A=[sqrt(Q(v,10))*p for p,v in zip([I,X,Y,Z],[1,3,3,3])]
        eq(sum((x*x for x in A), sp.zeros(2)),I)
        G=sp.Matrix([[scalar(tr((I+y*a)*x)/4) for x in A] for y in (1,-1)])
        assert scalar(tr((2*G.T*G)**2))==Q(1,10)
    J=eye(4)
    UU=kron(U,U)
    A=[sqrt(2)*(J+5*UU),sqrt(8)*(kron(U,I)+kron(I,U)),
       sqrt(2)*(kron(U,I)-kron(I,U)),sqrt(8)*(kron(V,V)+kron(W,W)),
       sqrt(8)*(kron(V,W)-kron(W,V))]
    A=[x.applyfunc(scalar) for x in A]
    eq(sum((x*x for x in A),sp.zeros(4)),104*J)
    for x in A:
        eq(x,x.H)
        eq(x*UU,UU*x)
    F=sp.Matrix([[1,x,y,x*y] for x,y in product([1,-1],repeat=2)])
    q=diag(*[(1+Q(x*y,3))/4 for x,y in product([1,-1],repeat=2)])
    P=F.T*q*F
    K=diag(1,3,3,9)
    assert tr(K*P*K*P)==104
    for a,b in product([X,Y,Z],repeat=2):
        words=[J,kron(a,I),kron(I,b),kron(a,b)]
        C=sp.Matrix([[scalar(tr(w*x)/4) for x in A] for w in words])
        eq(C*C.T,P*K*P)
        probs=F*sp.Matrix([scalar(tr(w*(J+UU))/4) for w in words])/4
        eq(probs,q*sp.ones(4,1))
        G=F*C/4
        assert scalar(tr((G.T*q.inv()*G)**2))==104
    print("One-site and two-site checks passed for all settings.")
if __name__=="__main__":
    check_edge()
    check_three()
    check_one_two()

