"""Plot the shape mismatch and the limiting mean product."""
import numpy as np
from scipy.optimize import brentq
import matplotlib.pyplot as plt
from independent import tip,m
ink='#17354F';teal='#047A6A';red='#AF4224';pale='#F8E7DE'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#B8C6D0','xtick.color':ink,'ytick.color':ink})
fig,(a,c)=plt.subplots(1,2,figsize=(10.8,3.6))
fig.subplots_adjust(left=.08,right=.975,bottom=.20,top=.84,wspace=.33)
for ax in a,c:ax.axhline(0,lw=1,color=ink,alpha=.65)
b=m.findroot(lambda b:tip(b)[0],4.5*m.pi)
R,L=tip(b)[1],tip(b,True)[1]
r,l=[m.findroot(f,(.9/b,1.2/b)) for f in [R,L]]
s=(r+l)/2
X=np.linspace(-.52,.52,160)
a.axvspan(float((l-s)*b**3),float((r-s)*b**3),color=pale)
for f,col,tag in [(R,teal,'Direct'),(L,ink,'Adjoint')]:
    a.plot(X,[float(f(s+v/b**3)*b*b) for v in X],lw=2.5,color=col,label=tag)
a.text(.0,.82,'Opposite signs',ha='center',fontsize=10,color=red)
a.set(xlabel=r'Scaled shift from midpoint  $b^3(1-x-s)$',ylabel=r'Scaled mode  $b^2 U$',
      xlim=(-.52,.52),ylim=(-1.35,1.35))
a.set_title('A    Two nodes in mode 5',loc='left',weight='bold',pad=12)
a.legend(frameon=False,fontsize=9,loc='lower left')
t=brentq(lambda v:np.cos(v)-np.sin(v)+np.exp(-v),1,1.1)
star=np.sqrt(3)*np.exp(-t)/(2*np.sin(t)*t**3)
x=np.linspace(0,.49,200)
y=np.exp(-2*t)*((x/star)**2-1)
c.axvspan(0,star,color=pale)
c.plot(x,y,color=teal,lw=2.7)
c.scatter([star],[0],s=50,color=red,zorder=4)
c.annotate(r'$\lambda_*=0.31778\ldots$',xy=(star,0),xytext=(.11,.092),color=ink,
           arrowprops=dict(arrowstyle='->',color=ink))
c.text(.04,-.055,'Weak drag excites',fontsize=10,color=red)
c.set(xlim=(0,.49),xlabel=r'Width coefficient  $\lambda$',ylabel='Limiting scaled product')
c.set_title('B    Tuned placement at the first node',loc='left',weight='bold',pad=12)
fig.savefig('nodes.png',dpi=210)
