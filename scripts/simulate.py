import numpy as np
from math import log
rng=np.random.default_rng(1608)
def logit(p):return np.log(p/(1-p))
b=.5;j=56/256
n=32768
r=np.sqrt(log(400)/(2*n))+.004
for star in [True,False]:
 for k in [1.99,2.01]:
  def prob(u):return np.cosh(2*b*u)/(1+np.cosh(2*b*u)) if star else 1/(1+np.exp(-2*j*u))
  p,q=prob(1),prob(k)
  a,d=rng.binomial(n,[p,q],(10000,2)).T/n
  s=1 if star else -1
  def stat(a,d):return (logit(d)-np.maximum(1.99*logit(a),2.01*logit(a)))/(1.01*log(2))
  y=stat(a+r+s*.004,d-r-s*.004)
  print(star,k,p,q,r,stat(p+2*r,q-2*r),np.mean(y>0),np.median(y))
N=160;M=768;n=128;x=3;b=.375;j=33/256
h=x/M;T=log(400);err=.0005
for star,k in [(True,1.99),(True,2.01),(False,2.01)]:
 def P(u,X):
  c=np.cosh(2*u*b) if star else np.exp(2*u*j)
  return np.array([c*np.exp(-2*X),2+0*X,c*np.exp(2*X)]).T/(2+2*c*np.cosh(2*X))[...,None]
 def F(u):
  c=np.cosh(2*u*b) if star else np.exp(2*u*j)
  return .5*log((1+c*np.cosh(2*u*x))/(1+c))
 def lower(A,B):return (B-2.01*A)/1.01/log(2)-1
 def draw(p):
  C=rng.multinomial(n*N//2,p)
  return (C[:,2]-C[:,0]).sum()/(n*N//2)
 a=P(1,h*np.arange(1,M+1));d=P(k,k*h*np.arange(M))
 # integral at second temperature expressed as average with physical field; ratio divide by k
 def low(A,B):return np.minimum(2.01/1.01*(B-A),1.99/.99*(B-A))/log(2)-1
 R=T/(n*N)
 print('analytic',star,k,F(k)/k-F(1),low(F(1)+h+2*R+2*x*err,F(k)/k-2*h-2*R/1.99-2*x*err))
 s=1 if star else -1
 v=np.array([low(h*draw(a)+R+(1+s)*x*err,h*draw(d)-R/1.99-(1+s)*x*err) for _ in range(2000)])
 print((v>0).mean(),np.quantile(v,[.01,.5]))
