"""Outward rate bounds for the spectral cutoff and its statistical consequence."""
from mpmath import iv as V
V.dps=50
f,L,E=V.mpf,V.ln,V.exp
a=f(7)/8
K=8*f('1.2698')
p=f('.8542')
z=4*p/3-1
C=((1+3*z*z)**8+3*(1-z*z)**8)/4
delta=f('.027559407')
slope=a*L(3)+2*L(p/(9*(1-p)))
def lin(x):return a*L(f('.4'))+2*L(10*(1-p))-L(C)/8+slope*x-(2-a)*delta
def D(x):
    if x==1:return -L(f('.9'))
    return x*L(x/f('.9'))+(1-x)*L((1-x)/f('.1'))
def show(name,x):print(name,V.nstr(x,20))
def atanh(t):return L((1+t)/(1-t))/2
def cosh(t):return (E(t)+E(-t))/2
def profile(x,y):
    F=(1+2*cosh(y))/3
    k=(E(y)-E(-y))/(3*F)
    t=x*k
    v=atanh(t)/y
    g=t*atanh(t)+L(1-t*t)/2
    ell=y*t-x*L(F)
    q=x/(x+(1-x)*F)
    return F,k,t,v,g,ell,q
y=f('.22457')
v0=f('.75')
assert slope<a*L(3)/3 and lin(v0)+a/3*(D(v0)-delta)>f('.013')
x=f(['.75','.76'])
v=2*x/3
assert (K*(1+v)-1)*lin(x)+a*(K*v-1)*(D(x)-delta)>f('.02')

# Fixed q,r: concavity of the cleared margin in x.
kap=f('.0024')
Kp=K*(1+kap)
minimum=f(1)
for i in range(7600,10000,2):
    u=f(i+1)/10000
    F,k,t,v,g,ell,q=profile(u,y)
    assert 2*v<4*q/3 and q>f('.75') and q<1 and v>f('.5') and v<f('.67')
    logXi=L(1-q+q*F)+L(1-t*t)/(2*v)

    for x in (f(i)/10000,f(i+2)/10000):
        dq=L(10*(1-q))+x*L(q/(9*(1-q)))
        W=Kp*(1+v)-1
        assert 0<W and W<17
        dnum=delta-D(x)-v*(D(x)-dq+logXi)
        val=W*lin(x)+a*((1-Kp*v)*delta-D(x)+Kp*v*(dq-logXi))+2*kap*dnum
        if val<minimum:minimum=val
        assert val>f('1.17e-7'),(i,val)
show("smallest endpoint margin",minimum)
show("upper base at 0.1 bit",100*E(-2*delta))
assert f('94.63726989') < 100*E(-2*delta) < f('94.63726990') < f('94.63727')
assert 3*delta<f('.1') and L(f('.4'))+3*(delta+f('.1'))<0



# Fixed-precision transfer and residual bounds.
cost=-f(3)/2*L(f('.9')**(f(2)/3)*f('.75')**(f(1)/3)+f('.1')**(f(2)/3)*f('.25')**(f(1)/3))-L(f('1.0048'))/2
show('two-noise saving',cost)
assert cost>f('.023')
assert f('.003') < cost
assert L(f('.4')) + f('.003') + f('.001')/5 < 0
z=f(3)/4
phi=lambda y:(1+y)*L(1+y)-y
q=L(7)/3
l=(phi(z)+phi(-z))/2-q*z*z
u=q-1-L(q)
g=f('.00001')
b=(1+2*g)*L(1+2*g)-2*g*L(2*g)
radius=(u-l)/2
assert radius<f('.06501')
assert (1+2*g)*radius+b/2 < f('.06512') < f('.066') < f('.1')*L(2)
show('regularized envelope radius',(1+2*g)*radius+b/2)

