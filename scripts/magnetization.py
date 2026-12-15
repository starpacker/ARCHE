import numpy as np
b=.31;q=np.exp(.016);a=np.exp(-2*b)/q;c=(a-1-np.log(a))/(1-a)**2
den=4*b+(1+2*c)/q*2*b*np.exp(2*b)+c/q**2*4*b*np.exp(4*b)
def test(p,r,G,z):
 lo=p/z-4*b*np.exp(2*b)*p
 hi=r/z+(8*b+1)*np.exp(4*b)*r
 return (np.log(q)+(1+2*c)*(lo/q-1)-c*(hi/q**2-1)-4*(G+z*np.expm1(2*b)))/den
from scipy.special import comb
z=.0001;x=-np.log(z)/2
N=800000;M=20000;h=x/M;T=np.log(600)
rng=np.random.default_rng(17983)
def rad(u,n):
 V=z*np.exp(2*u*b+.01)/(1-u*b)
 return np.sqrt(2*V*T/(N*n))
def prob(X,u,pos):
 j=np.arange(5)
 w=np.tanh(.008*u) if pos else np.tanh(u*np.arctanh(np.sqrt(np.tanh(.008))))**2
 P=np.exp(-2*np.asarray(X)[...,None]*j)*comb(4,j)*(1-w*(-1.)**j)
 return P/P.sum(-1,keepdims=True)
def obs(p,n):
 return rng.multinomial(N//4*n,p)@np.arange(5)/(N*n)
dg=h+T/N+.00004
for n in [4000000]:
 R=[rad(i,n)+1e-8 for i in (1,2)]
 print('budget',n,R,dg,'tilt',[2*T/(N*n*rad(i,n)) for i in (1,2)])
 for pos in [True,False]:
  I=prob(h*np.arange(M),1,pos)
  G=-np.log1p(-np.tanh(.008)*np.tanh(x)**4)/4
  p,r=[prob(x,u,pos) for u in (1,2)]
  P,Q=p@np.arange(5)/4,r@np.arange(5)/4
  vals=[]
  for it in range(1000):
   A,B=obs(p,n),obs(r,n)
   C=np.log(np.cosh(x))-x+2*h*obs(I,1).sum()
   vals.append([abs(A-P)<=R[0]-1e-8 and abs(B-Q)<=R[1]-1e-8 and -T/N<=C-G<=2*h+T/N,test(A-R[0]-1e-8,B+R[1]+1e-8,C+dg-h+.00004,z)])
  a,d=np.array(vals).T
  print(pos,a.mean(),(d>0).mean(),np.quantile(d,[.01,.5]))
