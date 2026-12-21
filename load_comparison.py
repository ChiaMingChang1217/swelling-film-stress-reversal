"""Separate the total load from the contribution attributed to feedback."""
from pathlib import Path
exec((Path(__file__).parent/'plates.py').read_text(encoding='utf-8-sig').split('fig=plt.figure')[0])
rows=[]
for _,r in cases.iterrows():
 t,off,on=hist[str(int(r.id))][:,:3].T
 q=t>=-1e-9;peak=np.where(q,off-on,-np.inf).argmax()
 rows.append([int(r.id),r.K,r['T'],r.R,-on.min()/1000,t[on.argmin()],-on[q][0]/1000,t[peak],(off-on)[peak],-on[peak]/1000,100*(off-on)[peak]/(-off[peak])])
v=pd.DataFrame(rows,columns='id K T R peak_MPa peak_time shutoff_MPa penalty_time penalty_kPa on_at_penalty_MPa pct_at_penalty'.split())
v.to_csv(folder/'load.csv',index=False)
vf=v[v.K==10].merge(df[['R','T']],on=['R','T'],validate='one_to_one')
q=vf[vf.R.isin([1,19])].sort_values(['T','R'])
x=q.pivot(index='T',columns='R',values='peak_MPa');y=q.pivot(index='T',columns='R',values='penalty_kPa')
print(len(vf),sum(x[19]<x[1]),sum(y[19]>y[1]),vf.pct_at_penalty.max(),vf.peak_time.min(),vf.peak_time.max(),(1-x.loc[3,19]/x.loc[.35,19])*100)
fig=plt.figure(figsize=(8.5,3.23))
for i,(vals,head,ylabel) in enumerate([(x,'Peak film compression','Peak ON compression (MPa)'),(y,'Peak effect of feedback','Peak OFF − ON (kPa)')]):
 title(.039+.491*i,.922,'ab'[i],head)
 a=ax(.091+.489*i,.19,.38,.635);grid(a)
 a.fill_between(vals.index.to_numpy(),vals[1].values,vals[19].values,color='#e3ebf0')
 for r,col in [(1,blue),(19,warm)]:
  a.plot(vals.index,vals[r],'.-',c=col,label=f'R = {r}',ms=5)
 a.set(xlim=(.3,3.03),xticks=[.35,1,1.5,2,2.5,3],xlabel='Insertion duration T',ylabel=ylabel)
 a.legend(loc='upper right',fontsize=8.5)
 if i:
  a.axvline(1.9954,ymax=.47,ls=':',color=mid,lw=1.1);a.annotate('Equal peaks',(1.9954,18.7),(1.83,27),arrowprops={'arrowstyle':'->','color':mid},fontsize=8.5)
save(7)
