"""Exact local certificate for both eigenvalue patterns in the guide estimate."""
from itertools import product
from math import comb
import sympy as sp

Q = sp.Rational
u, z, w = sp.symbols("u z w")
p = Q(".8542")
k = 8
kap = Q(".0024")
d = 4*p/3 - 1
C = ((1 + 3*d*d)**k + 3*(1 - d*d)**k)/4



def verify_multiplication():
    """Derive the one-site covariance directly, including Pauli phases."""
    P=[sp.eye(2),sp.Matrix([[0,1],[1,0]]),
       sp.Matrix([[0,-sp.I],[sp.I,0]]),sp.diag(1,-1)]
    B=sp.zeros(4,16)
    for i,j,k0 in product(range(4),repeat=3):
        B[k0,4*i+j]=sp.trace(P[k0]*P[i]*P[j])/2
    t,a,b,c,s,x,z0=sp.symbols('t a b c s x z0',real=True)
    H=sp.diag(t,a,a,b)
    for j,r in [(1,x),(3,z0)]:
        H[j,0]=(c+sp.I*s)*r
        H[0,j]=sp.conjugate(H[j,0])
    V=B*sp.kronecker_product(H,H.conjugate())*B.H
    w0=c*c
    E=sp.diag(t*t+2*(x*x+z0*z0)+2*a*a+b*b,
              2*a*(t+b)+2*(2*w0-1)*x*x, 2*a*(t+b),
              2*t*b+2*a*a+2*(2*w0-1)*z0*z0)
    E[0,1]=E[1,0]=2*c*x*(a+t)
    E[0,3]=E[3,0]=2*c*z0*(b+t)
    E[1,3]=E[3,1]=2*x*z0*(2*w0-1)
    E[2,3]=E[3,2]=-2*s*x*(a-b)
    assert (V-E).applyfunc(lambda y:sp.expand(sp.expand(y).subs(s**2,1-c**2))).is_zero_matrix
    print('Direct Pauli calculation of product covariance passed.')

verify_multiplication()

def poly(expr):
    return sp.Poly(expr, u, z, w, domain=sp.QQ)


def certify(flat):
    # Entries of the local second moment in the order 0, x, y, z.
    t, a, e = 1-p, p/3, p/9
    t,a=t*(1+kap*u),a*(1+kap*u/3)
    if flat: b,a = a,a-e*u
    else: b = a - 2*e*u
    X, Z = (1-p)*(1+kap)**2*e*u*(1-z), (1-p)*(1+kap)**2*e*u*z
    D0 = t*t + 2*(X+Z) + 2*a*a + b*b
    Dx = 2*a*(t+b) + 2*(2*w-1)*X
    Dy = 2*a*(t+b)
    Dz = 2*t*b + 2*a*a + 2*(2*w-1)*Z
    # Squared off-diagonal entries and the signed triangle product.
    h = 4*(t+a)**2*w*X
    q = 4*(t+b)**2*w*Z
    l = 4*(2*w-1)**2*X*Z
    g = 4*(a-b)**2*(1-w)*X
    r = 8*(t+a)*(t+b)*w*(2*w-1)*X*Z
    D0, Dx, Dy, Dz, h, q, l, g, r = map(
        poly, (D0, Dx, Dy, Dz, h, q, l, g, r)
    )

    # Principal 0,x,z characteristic polynomial, then expand in the y row.
    c1 = -(D0+Dx+Dz)
    c2 = D0*Dx + Dx*Dz + D0*Dz - h - q - l
    c3 = -D0*Dx*Dz + Dz*h + Dx*q + D0*l - 2*r
    coef = [poly(1), c1-Dy, c2-Dy*c1-g, c3-Dy*c2+g*(D0+Dx),
            -Dy*c3-g*(D0*Dx-h)]
    # Newton identities. The zeroth power has trace four.
    power = [poly(4)]
    for j in range(1, k+1):
        value = -j*coef[j] if j <= 4 else poly(0)
        for i in range(1, min(4, j-1)+1):
            value -= coef[i]*power[j-i]
        power.append(value)

    gap = poly(C) - 4**(k-1)*power[k]
    degrees = gap.degree_list()
    assert degrees == (16, 5, 8)
    indices = list(product(*(range(n+1) for n in degrees)))
    monomial = gap.as_dict()
    coeff = {idx: monomial.get(idx, 0) for idx in indices}
    for axis, n in enumerate(degrees):
        # x^j = sum_{i >= j} binom(i,j)/binom(n,j) B_i^n(x).
        updated = {}
        for idx in indices:
            i = idx[axis]
            updated[idx] = sum(
                coeff[idx[:axis] + (j,) + idx[axis+1:]]
                * Q(comb(i, j), comb(n, j)) for j in range(i+1)
            )
        coeff = updated

    for (i,j,widx),value in coeff.items():
        required=Q('.026') if i<=12 else Q('.07') if flat else Q('.39')*j/5-Q('.026')
        assert value>=C*Q(i,16)*required,(i,j,widx)
    print("Flat correction" if flat else "One-dimensional correction",len(coeff),"coefficients verified")
certify(False)
certify(True)
assert Q('.39')*Q('.38')**2-Q('.026')>Q('.026')
assert Q('.62')*Q('.07')-Q('.38')*Q('.026')>Q('.026')
assert 2*kap/3<Q('.026')/16

