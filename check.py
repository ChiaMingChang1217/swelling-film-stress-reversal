from pathlib import Path
import numpy as np,pandas as pd
from scipy.signal import lfilter
from scipy.optimize import brentq
from solver import *
base=Path(__file__).parent
d=base/'data'
cases=pd.read_csv(d/'cases.csv')
h=.005;w=(1/.35-1)/2
def factors(r):
 return 1/(1+h/np.array([12/(1+r),12*r/(1+r)]))
def branches(x,r):
 return np.array([w*lfilter([a,-a],[1,-a],x) for a in factors(r)])
def inverse(s,r):
 a,b=factors(r);return lfilter([1,-a-b,a*b],[1+w*(a+b),-a-b-w*(a+b+2*a*b),a*b*(1+2*w)],s)
def test():
 traces={};parts=[];record=[]
 assert len(cases)==598 and not cases.duplicated(['T','K','R']).any()
 with np.load(d/'histories.npz') as hist:
  for i,row in cases.iterrows():
   time,u,v,eo,en,co,cn,mo,mn=hist[str(i)].T
   assert min(co.min(),cn.min())>0 and np.isfinite(hist[str(i)]).all()
   q=time>=-1e-9;s=u-v;r=row.R;t=row['T'];x=inverse(s,r);b=branches(x,r)
   assert max(abs(s-x-b.sum(0)))<1e-6
   assert np.isclose(s[q].max(),row.centre) and np.isclose(-s[q][0],row.relief) and np.isclose((eo-en)[q].max(),row.edge)
   assert max(u[q].max(),v[q].max())<0
   ix=np.flatnonzero((s[:-1]<0)&(s[1:]>=0))
   record.append([i,min(co.min(),cn.min()),max(abs(mo).max(),abs(mn).max()),len(ix),time[ix[-1]+1] if len(ix) else np.nan])
   if r in (1,19):traces.setdefault((row.K,t),{})[r]=(time,s,x,b)
 for (k,t),pair in traces.items():
  if len(pair)!=2:continue
  P={};bounds=[]
  for j,(time,s,x,b) in pair.items():
   q=time>=-1e-9;peaks=[]
   for i in (1,19):
    val=(x+branches(x,i).sum(0))[q];P[i,j]=val.max();peaks.append(np.argmax(val))
   z=branches(x,19).sum(0)-branches(x,1).sum(0)
   low,high=z[q][peaks]
   assert low-1e-7<=P[19,j]-P[1,j]<=high+1e-7
   bounds.extend([low,high])
  g=(P[19,1]-P[1,1]+P[19,19]-P[1,19])/2
  gap=P[19,19]-P[1,1]
  parts.append([k,t,g,gap-g,gap,*bounds])
 f=pd.DataFrame(parts,columns='K T kernel path gap low1 high1 low19 high19'.split()).sort_values(['K','T'])
 f.to_csv(d/'exchange.csv',index=False)
 m=pd.DataFrame(record,columns='id Cmin mass n_up last_up_step'.split());m.to_csv(d/'checks.csv',index=False)
 print(m.n_up.value_counts(),m.last_up_step.min(),m.Cmin.min(),m.mass.max())
 print(f.query('K==10 and T in [0.35,2,3]').to_string(index=False))
 print('intervals',len(f),'discrete root',brentq(lambda u:sum(factors(19)**(u/h))-sum(factors(1)**(u/h)),.5,20))
 return traces,f
if __name__=='__main__':test()
