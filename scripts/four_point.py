import sympy as s, numpy as np
from scipy.optimize import root, least_squares
from itertools import combinations,product
from fractions import Fraction as F
# weights relative all aligned. x_e=exp(2 beta K_e)
edges=[(0,1),(0,2),(0,3),(1,2),(1,4),(2,4)]
X=s.symbols('a b c d e f')
w=[[] for i in range(5)]
for z in product([0,1],repeat=5):
 w[sum(z[:4])].append(s.prod(t for t,(i,j) in zip(X,edges) if z[i]!=z[j]))
q=s.Rational(3,2)
G=s.Matrix([sum(v**u for v in w[k])-s.binomial(4,k)*q**(u*(k%2))*sum(v**u for v in w[0]) for u in [1,2] for k in [1,2]])
assert w[0]==w[4][::-1] and sorted(map(str,w[1]))==sorted(map(str,w[3]))
G=G.subs({X[3]:s.Rational(35435,10000),X[4]:s.Rational(32494,100000)})
T=[X[i] for i in [0,1,2,5]]
p=s.nsolve(G,T,[1.437,1.06,.279,.34],prec=65,maxsteps=200)
print(p)
P={a:s.Rational(round(b*10**24),10**24) for a,b in zip(T,p)}
J=G.jacobian(T);R=J.subs(P).inv()
r=s.Rational(1,10**14)
d=max(abs(x) for x in R*G.subs(P))
# nonnegative monomial majorant on positive box
def bound(f):
 return sum(abs(v)*s.prod((P[a]+r)**k for a,k in zip(T,m)) for m,v in s.Poly(f,*T).terms())
b=max(sum(bound(s.diff(J[i,j],a)) for a in T for j in range(4)) for i in range(4))
c=max(sum(abs(R[i,j]) for j in range(4)) for i in range(4))*b*r
print(P,float(d),float(c),float(b),float(max(sum(abs(R[i,j]) for j in range(4)) for i in range(4))))
assert min(P.values())>r and d+c*r<r
import numpy as np
rng=np.random.default_rng(628)
for n in [200000,500000,1000000]:
 for signal in (True,False):
  p=np.array([[2,8*1.5**(u*signal),6] for u in (1,2)])
  p/=p.sum(axis=1)[:,None]
  y=np.stack([rng.multinomial(n,r,10000) for r in p],axis=1)/n
  d=(np.log(1200)/(2*n))**.5
  h=d+.001
  a=(y[:,0,1]-h)/(4*(y[:,0,0]+h))
  b=(y[:,1,1]+h)/(4*(y[:,1,0]-h))
  c=(y[:,0,2]+h)/(3*(y[:,0,0]-h))
  v=np.maximum(0,b-a*a)
  m=a-np.sqrt(3*v)
  margin=4/3*(np.log(a)-v/(a*a)*(-np.log(np.maximum(m/a,1e-20))-(1-m/a))/np.maximum((1-m/a)**2,1e-20))-np.log(c)
  print(n,signal,d,np.mean(abs(y-p).max((1,2))<=d),np.mean((margin>0)&(m>0)),np.quantile(margin,[.01,.5]))
