"""Replay one pair from the published grid. Default is a short implementation check."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from check import *
import argparse
args=argparse.ArgumentParser()
args.add_argument('--case',type=int)
args.add_argument('--fields',action='store_true')
v=args.parse_args()
if v.fields:
 import inspect
 src=inspect.getsource(solve).replace('maps.append(field)','maps.append((field.copy(),c.reshape(X.shape).copy()))').replace('(0,.3,.5,1)','(0,.43)').replace('np.array(maps)','maps')
 env=solve.__globals__.copy();exec(src,env)
 with np.load(d/'fields.npz') as z:
  for i,key in enumerate(['off','on']):
   a,fields,x,y=env['solve'](24,.35,19,i,dt=.0025,rest=.43,ref=2,kappa=10)
   for m,(stress,c) in enumerate(fields):
    np.testing.assert_allclose(stress/1000,z[key+'S'][m],atol=1e-7)
    np.testing.assert_allclose(1500+CV*.1/F*c,z[key+'C'][m],atol=1e-7)
 print('Field replay passed')
elif v.case is not None:
 row=cases.set_index('id').loc[v.case]
 with np.load(d/'histories.npz') as hist:
  for j in [0,1]:
   a=solve(int(row.n),row['T'],int(row.R),j,dt=row['dt'],rest=row.rest,ref=int(row.ref),kappa=row.K or None,c0=row.C)[0]
   np.testing.assert_allclose(a[:,[0,5,6,13]],hist[str(v.case)][:,[0,1+j,3+j,5+j]],atol=1e-6)
 print('Replay passed',v.case)
else:
 import inspect
 src=inspect.getsource(solve).replace('history.append([k*dt-T,','base=(D@eps)[:m].reshape(4,nz,nx).mean(0)*stress0;raw=(base[left]*wt[left]).sum()/.125**2;history.append([k*dt-T,').replace('c0+cs*c.min()])','c0+cs*c.min(),raw])')
 env=solve.__globals__.copy();exec(src,env)
 for t in (.35,3):
  for r in (1,19):
   a,b=[env['solve'](8,t,r,i,dt=.01,rest=2,ref=2,kappa=10)[0] for i in (0,1)]
   x=a[:,-1]-b[:,-1];s=a[:,5]-b[:,5];p=1/(1+.01/np.array([12/(1+r),12*r/(1+r)]))
   q=np.zeros(2);error=0.
   for prescribed,response in zip(x,s):
    val=(response+w*(p@q))/(1+w*p.sum())
    error=max(error,abs(prescribed-val),abs(response-prescribed-w*(p@(prescribed-q))))
    q=p*q+(1-p)*prescribed
   print(t,r,error);assert error<1e-7

