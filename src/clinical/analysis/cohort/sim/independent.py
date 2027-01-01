"""Second optimizer and parameterization, same synthetic completions."""
import numpy as np
from scipy.optimize import root
from scipy.special import expit
def refit(X,v,z,y,targets,lim):
 W=np.maximum(lim[0],np.minimum(v,lim[1]))
 C=np.column_stack((X,W[:,0]/10,W[:,1]/10,np.log(W[:,2]),np.log(W[:,3])))
 m=C.mean(0);m[0]=0
 C=(C-m)/np.maximum(1,C.std(0))
 D=np.column_stack([z==1,z==0,C])
 def grad(b):return (expit(D@b)-y)@D
 def jac(b):
  e=expit(D@b);return (D.T*(e*(1-e)))@D
 q=root(grad,np.zeros(D.shape[1]),jac=jac,method='hybr',options={'xtol':1e-11})
 assert abs(grad(q.x)).max()<1e-6
 res=[]
 for ok in targets:
  pred=C[ok]@q.x[2:];a=expit(pred).mean();b=expit(pred+q.x[0]).mean()
  res.extend([a,b,(a-b)*100,-q.x[0]])
 return res
