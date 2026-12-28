"""Outward intervals for lower bound and exact checks of likelihood coloring."""
from itertools import product, permutations
from collections import Counter
from mpmath import iv as V
V.dps = 60
f,L,E,S=V.mpf,V.ln,V.exp,V.sqrt
def show(name,val):print(name,V.nstr(val,22))
def check(name,a,b):
    assert a<b,(name,a,b)
    show(name+" slack",b-a)
log2,log3,log4=L(2),L(3),L(4)
x,y,p,near=map(f,(".00132315",".03913232",".77958580865",".016"))
def h(x):return -x*L(x)-(1-x)*L(1-x)
def a(x):return h(x)+x*log3
hr,ht,hh=a(x),a(y),a(x+y)
edge=f(".75")-x/2+S(3*x*(1-x))*(1-x-y)/(2*(1-x))
base=16*E(2*(p*log3-hr-hh+ht))
for name,val in zip(("h_r","h_t","h_st","edge","lower exponent base"),(hr,ht,hh,edge,base)):show(name,val)
assert p<f('.779585808655')<edge
assert f("85.7204417974")<base<f("85.7204417975")
check('central sphere',hh,log3)
check('physical sphere',hr,log3)
check('disjoint exponent',h(y)-(1-x)*h(y/(1-x)),f('.00006'))
check('count ratio',(x+y)/(3*(1-x-y)),f('.02'))
check('average at zero',(hr/2+ht-hh)/x,f('.081'))
v=f('.08')*x
check('average at 0.08',(a(y+v)-a(x+y)+(a(x)-a(v))/2)/(x-v),f('-.026'))
check('monotonicity',2*x,(1-x-y)*y)
v=f('.41')*x
check('low shell norm ratio',(S(3*v)+v)/(2*(p-f('.75'))),f('.692'))
check('low shell exponential decay',L(f('.692'))/4,f('-.091'))
check('near count',a(near),f('.100'))
check('seed degree',x+f('.01'),near)
check('frame intersection',3*hh,log4)
check('distance',a(f('.421'))+hh,log4)
check('crossing',hh,log2)
check('initial label list',43*ht,42*hh)
check('coset list',41*a(f('.41'))+40*hh,40*log4)
check('weighted union',log3,32*(log4-log3-hh-f('.03')))
check('weighted tail',hr+x*log4,f('.03'))
check('exceptional full',hh+hr+f('.00012'),log4)
check('exceptional near',hh+f('.100'),log4)
check('single far fold',hr,near*log3)
check('distant folds',2*hh+hr,f('.41')*log3)
check('transpose',hh+(f('.100')+hr)/2,log2)
check('near trace variance',f('.200')+hh+(hh-hr)/2,log2)
check('vectorized covariance',f('.100')+ht+hh,log2)
check('column covariance',hh-ht+f('.00006'),log2)
check('basis variance',hr+2*hh+f('.00012'),log2)
check('basis norm',hr+hh+f('.00006'),log2)
assert hh>hr and hh>ht and base>36
# Ordered noncommutative products are represented by tuples.
# Test the coefficient of every word, including those with repeats.
for n,k in [(4,2),(5,3),(6,4)]:
    got=Counter()
    for col in product(range(k),repeat=n):
        got.update(product(*[[s for s in range(n) if col[s]==i] for i in range(k)]))
    assert got==Counter({u:k**(n-k) for u in permutations(range(n),k)})
print("All lower bound intervals and ordered coloring tests passed.")


