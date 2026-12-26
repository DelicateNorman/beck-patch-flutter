"""Numerical diagnostics. Run disk.py for rigorous finite certificates."""
from mpmath import mp as m
from json import load
m.dps=100

def prop(z,damping,distance):
    # Solve the quartic and propagate in its exponential basis, unscaled state.
    q=m.sqrt(1-4*z*(z+damping))
    roots=[sign*m.sqrt((-1+side*q)/2) for side in [1,-1] for sign in [1,-1]]
    V=m.matrix([[r**i for r in roots] for i in range(4)])
    return V*m.diag([m.exp(distance*r) for r in roots])*V**-1

def pole(row):
    s,h,g,re,im=map(m.mpf,[row[k] for k in ['s','h','gain','re','im']])
    def f(z):
        T=prop(z,0,s-h)*prop(z,g/(2*h),2*h)*prop(z,0,1-s-h)
        return m.det(T[2:,2:])
    center=m.mpc(re,im)
    root=m.findroot(f,center,tol=m.mpf('1e-65'))
    assert abs(center-root)<m.mpf('1e-56')
    print('pole recovered',m.nstr(root,14), 'error < 1e-56')

def tip(b,left=False):
    # Start with the two zero-force conditions at the tip.
    a=m.sqrt(b*b-1)
    ratio=(a/b)**2 if left else (b/a)**2
    def value(r):
        return m.cosh(a*r)+m.cos(b*r)/ratio
    def slope(r):
        return m.sinh(a*r)/a+m.sin(b*r)/(b*ratio)
    C=-value(1)/slope(1)
    residual=a*m.sinh(a)-b*m.sin(b)/ratio+C*value(1)
    return residual,lambda r:value(r)+C*slope(r)

def sample(n):
    b=m.findroot(lambda b:tip(b)[0],(n-.5)*m.pi,tol=m.mpf('1e-48'))
    direct=tip(b)[1]
    err,left=tip(b,True)
    assert abs(err)<m.mpf('1e-45')
    # Locate both nodes by shooting backwards. Center at their midpoint.
    r,l=[m.findroot(f,(.9/b,1.2/b)) for f in [direct,left]]
    s=(r+l)/2
    tau=m.findroot(lambda t:m.cos(t)-m.sin(t)+m.exp(-t),1)
    split=m.exp(-tau)/m.sin(tau)
    assert abs((r-l)*b**3/split-1)<2/n**2
    vals=[]
    for la in [m.mpf('.25'),m.mpf('.38')]:
        h=la*s**3
        prod=m.quad(lambda y:direct(s+h*y)*left(s+h*y),[-1,1],method='gauss-legendre')/2
        vals.append(b**4*prod)
    assert vals[0]<0<vals[1]
    print(n,*[m.nstr(t,11) for t in (s,(r-l)*b**3,*vals)])

if __name__=='__main__':
    with open('unstable.json') as f:
        for row in load(f):pole(row)
    print('n center scaled_node_split scaled_product(.25) scaled_product(.38)')
    for n in [5,8,12,18,24,32]:sample(n)
