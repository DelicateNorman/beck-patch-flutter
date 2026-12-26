"""Strict instability certificates for a finite viscous patch on a Beck column."""
import sys,json
from fractions import Fraction
from pathlib import Path
from flint import arb as R, acb as C,acb_mat as Matrix,ctx
ctx.prec=384

def need(ok):
    if not ok:raise ValueError('invalid or inconclusive instability certificate')

def read(src):
    def obj(items):
        need(len(items)==len(dict(items)))
        return dict(items)
    return json.loads(Path(src).read_text(),object_pairs_hook=obj)

def number(x):
    need(type(x) in (int,str))
    try:f=Fraction(x)
    except (ValueError,ZeroDivisionError):raise ValueError('bad rational')
    return R(f.numerator)/f.denominator

def determinant(z,s,h,g,k):
    def travel(length,loss):
        A=Matrix([[0,k,0,0],[0,0,k,0],[0,0,0,k],[-z*(z+loss)/k**3,0,-R(1)/k,0]])
        return (A*C(length)).exp()
    T=travel(s-h,0)*travel(2*h,g/(2*h))*travel(1-s-h,0)
    return T[2,2]*T[3,3]-T[2,3]*T[3,2]

def check(row,verbose=False):
    need(type(row) is dict and set(row)=={'epsilon','s','h','gain','k','re','im','radius'})
    eps,s,h,g,x,y,r=[number(row[t]) for t in ['epsilon','s','h','gain','re','im','radius']]
    k=row['k']
    need(type(k) is int and k>0)
    need(0<eps<R(1)/2 and eps/2<s<eps and 0<h<eps/2 and g>0)
    need(0<r<R(1)/2 and x>r)
    z=C(x,y)
    need(abs(z)+1<k*k)
    M=2*(2*(R(k)+(1+g)/k)).exp()
    a=determinant(z,s,h,g,k)
    b=determinant(z+r,s,h,g,k)
    need(abs(b-a)>abs(a)+4*M*r*r)
    if verbose:print('growth',x.str(11),'frequency',y.str(11),'radius',r.str(4))
    return True

if __name__=='__main__':
    data=read(sys.argv[1] if len(sys.argv)>1 else 'unstable.json')
    need(type(data) is list and data)
    for row in data:check(row,True)
