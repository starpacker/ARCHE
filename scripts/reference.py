import numpy as np
rng=np.random.default_rng(181)
def bench(H,C,e):
 n=50000
 Y=rng.uniform(0,H,n)
 a,b,c,d=rng.uniform(-.01,.01,(4,n))
 u,v,w,r=rng.uniform(-.03,.03,(4,n))
 k=rng.uniform(-C,C,n)
 def f(t,y):
  t=t/6
  return a+b*t+c*t*t+d*t**3+(1+u+v*t+w*t*t+r*t**3)*y+.5*k*y*y+rng.choice([-1,1],n)*e
 def av(i,y):
  j=i+3; lam=(j*j-10)/(j*j-i*i)
  return (lam*(f(i,y)+f(-i,y))+(1-lam)*(f(j,y)+f(-j,y)))/2
 A=av(1,0);B=av(2,H);Z=av(3,Y)
 print(H, np.min((B-A)/H),max(abs(H*(Z-A)/(B-A)-Y)),(C*H*H/8+2*e)/.9)
bench(.0007,.05,2e-9)
bench(1,.00001,.000001)
import numpy as np
from scipy.special import comb
l=.31;q=np.exp(.016);z=.0001;x=-np.log(z)/2
N=800000;M=20000;h=x/M;T=np.log(1200);n=8000000
k=2.01;c=.8
def bound(p,r,G):
 a=p/z-4*l*np.exp(2*l)*p
 b=r/z+(4*k*l+1)*np.exp(2*k*l)*r
 d=4*l+(1+c*k)*2*l*np.exp(2*l)/q+c*2*k*l*np.exp(2*k*l)/q**1.99
 return (np.log(q)+np.minimum((1+c*k)*(a/q-1),(1+c*1.99)*(a/q-1))-c*(b/q**1.99-1)-4*(G+z*np.expm1(2*l)))/d
def rad(u):
 return np.sqrt(2*z*np.exp(2*u*l+.01)/(1-u*l)*T/(N*n))
def prob(X,u,pos):
 j=np.arange(5)
 w=np.tanh(.008*u) if pos else np.tanh(u*np.arctanh(np.sqrt(np.tanh(.008))))**2
 P=np.exp(-2*np.asarray(X)[...,None]*j)*comb(4,j)*(1-w*(-1.)**j)
 return P/P.sum(-1,keepdims=True)
def obs(p,n):
 return rng.multinomial(N//4*n,p)@np.arange(5)/(N*n)
rng=np.random.default_rng(418)
s=1.1e-8+2e-6*np.sqrt(2*T/n);g=.000050+2*x*1e-5*np.sqrt(2*T/M);G=-np.log1p(-np.tanh(.008)*np.tanh(x)**4)/4
for u,pos in [(1.99,True),(2.01,False)]:
 I=prob(h*np.arange(M),1,pos)
 p,r=[prob(x,i,pos) for i in (1,u)]
 P,Q=p@np.arange(5)/4,r@np.arange(5)/4
 print('min',bound(P-2*(rad(1)+s),Q+2*(rad(k)+s),G+2*h+2*(T/N+g)))
 vals=[]
 for it in range(500):
  A,B=obs(p,n),obs(r,n)
  C=np.log(np.cosh(x))-x+2*h*obs(I,1).sum()
  sign=1 if pos else -1
  vals.append([abs(A-P)<=rad(1) and abs(B-Q)<=rad(k) and -T/N<=C-G<=2*h+T/N,bound(A-rad(1)-(1+sign)*s,B+rad(k)+(1+sign)*s,C+T/N+(1+sign)*g)])
 a,d=np.array(vals).T
 print(pos,a.mean(),(d>0).mean(),np.quantile(d,[.01,.5]))
