from audit import audit
import numpy as np
from itertools import product
rng=np.random.default_rng(615)
s=np.array(list(product([-1,1],repeat=3)))
from tempfile import TemporaryDirectory
from pathlib import Path
with TemporaryDirectory() as folder:
 path = Path(folder) / "mock.csv"
 for pos in [True,False]:
  e=-.5*(s[:,0]+s[:,1])*s[:,2] if pos else -56/256*s[:,0]*s[:,1]
  with open(path,'w') as f:
   print('seq,block,beta_raw,bit0,bit1',file=f)
   for j,g in enumerate('ABCD'):
    b=1 if g in 'AD' else 2
    p=np.exp(-b*e);p/=p.sum()
    for i,r in enumerate(rng.choice(8,16384,p=p)):
     print(16384*j+i,g,256*b,*((1+s[r,:2])//2),sep=',',file=f)
  print(audit(path))
