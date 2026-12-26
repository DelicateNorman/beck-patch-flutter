from flint import arb as R,ctx
import sympy as S
ctx.prec=256
def profile(t):return t.cos()-t.sin()+(-t).exp()
def threshold(t):return R(3).sqrt()*(-t).exp()/(2*t.sin()*t**3)
lo=R(1)
hi=R(11)/10
assert profile(lo)>0 and profile(hi)<0
for _ in range(130):
    x=(lo+hi)/2
    if profile(x)>0:lo=x
    else:
        assert profile(x)<0
        hi=x
tau=lo.union(hi)
star=threshold(tau)
assert R('0.317784377403800719423')<star<R('0.317784377403800719424')
print('tau',tau.str(27),'lambda_*',star.str(27))
x=R(37)/20
assert (1+x.cosh()*x.cos())>0 and (1+R(2).cosh()*R(2).cos())<0
assert x**2*(x**2-2)>R('1.7')*R('2.7')
assert R('1.7').sqrt().sinh()>(1+1/R('1.7')).sqrt()

# Clamped basis tip determinant for each type of mode.
a,b,m,C,S1,c,s=S.symbols('a b m C S c s')
tip=S.Matrix([[C+m*c,S1+m*a*s/b],[a*S1-m*b*s,a*C+m*a*c]])
target=a*(1+m**2)+2*a*m*C*c+(b**2-a**2)*m*S1*s/b
assert S.expand(tip.det()-target).subs({C**2:1+S1**2,c**2:1-s**2}).expand()==0
for m0 in (a**2/b**2,b**2/a**2):
    assert S.simplify(target.subs(m,m0)/(2*a*m0*C)-c-(b**2-a**2)*S1*s/(2*a*b*C)
                      -(a**4+b**4)/(2*a**2*b**2*C))==0
print('root bracket, gap input, denominator and determinants checked')
