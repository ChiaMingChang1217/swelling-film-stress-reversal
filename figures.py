from check import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.collections import LineCollection
import inspect
folder=base/'figures';folder.mkdir(exist_ok=True)
blue='#194368';teal='#067e78';red='#ba4928';gold='#dd8b23'
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlesize':10})
def save(key):
 for ext,dpi in [('pdf',600),('png',600),('view.png',125)]:fig.savefig(folder/(key+'.'+ext),dpi=dpi,bbox_inches='tight')
 plt.close(fig)
traces,parts=test()
src=inspect.getsource(solve).split(' i=np.arange(N)')[0]+' return xx,zz'
exec(src)
X,Y=solve(16,.35,19,1,ref=2)
print('mesh',len(X)-1,len(Y)-1)
fig,(a,b)=plt.subplots(1,2,figsize=(8,2.65),gridspec_kw={'width_ratios':[1.85,1]},layout='constrained')
a.add_collection(LineCollection([[(x,0),(x,1)] for x in X]+[[(0,y),(3,y)] for y in Y],colors='#7092a5',linewidths=.32))
for x,c,txt in [(0,red,'A'),(2.875,teal,'B')]:
 a.add_patch(Rectangle((x,.875),.125,.125,facecolor=c,alpha=.88));a.text(x+.0625,.69,txt,ha='center',weight='bold',color='black')
for x in np.linspace(.25,2.75,11):a.annotate('',(x,1),(x,1.23),arrowprops=dict(arrowstyle='->',lw=1,color=blue))
a.text(1.5,1.27,'Traction-free surface   /   inward flux',ha='center')
a.text(1.5,-.15,'Impermeable support   /   springs or fixed base',ha='center')
a.text(-.1,.5,'Symmetry',rotation=90,ha='center',va='center',fontsize=8)
a.text(3.1,.5,'Free edge',rotation=90,ha='center',va='center',fontsize=8)
a.set(xlim=(-.22,3.22),ylim=(-.26,1.48),aspect='equal');a.axis('off');a.set_title('(a)  Computed half-strip mesh',loc='left')
for T,c in [(.35,red),(3,blue)]:b.plot([0,T,T,T+5],[1/T,1/T,0,0],color=c,lw=2,label=f'T = {T}')
b.set(xlabel='Time / $t_D$',ylabel='Inward flux (scaled)',xlim=(0,8),ylim=(-.1,3.15));b.set_title('(b)  Equal uptake',loc='left');b.legend(frameon=False);save('Fig1')
fig,axs=plt.subplots(1,2,figsize=(8,3),layout='constrained')
for ax,T in zip(axs,[.35,3]):
 for R,c in [(1,blue),(19,red)]:
  t,s,*_=traces[10,T][R];q=(t>=-.2)&(t<=1.7);ix=np.where(t>=0,s,-np.inf).argmax()
  ax.plot(t[q],s[q],c=c,label=f'R = {R}',lw=2);ax.scatter(t[ix],s[ix],color=c,s=18)
 ax.axvspan(-.2,0,color='#e6ecf1');ax.axhline(0,c='0.4',lw=.7)
 ax.set(xlabel='Time from shutoff / $t_D$',ylabel='OFF − ON (kPa)',xlim=(-.2,1.7));ax.set_title(('(a)  Fast' if T<1 else '(b)  Slow')+f' insertion, T = {T}',loc='left')
 ax.legend(frameon=False)
save('Fig2')
z=np.load(d/'fields.npz')
fig,axs=plt.subplots(2,2,figsize=(8.4,3.95),layout='constrained')
for row,(key,lbl,scale) in enumerate([('C','ΔC (mol m$^{-3}$)',1),('S','Δσ$_{xx}$ (kPa)',1000)]):
 diff=(z['off'+key]-z['on'+key])*scale;lim=abs(diff).max()
 for j,ax in enumerate(axs[row]):
  f=ax.pcolormesh(z['x'],z['y'],diff[j],shading='gouraud' if row==0 else 'flat',cmap='RdBu_r',vmin=-lim,vmax=lim)
  ax.set(aspect='equal',ylabel='z/L',yticks=[0,.5,1])
  if row==0:ax.set_title(['(a)  Shutoff','(b)  Rest time = 0.43 $t_D$'][j],loc='left')
  else:ax.set_xlabel('x/L')
  ax.add_patch(Rectangle((0,.875),.125,.125,fc='none',ec='k',lw=.85))
 fig.colorbar(f,ax=axs[row],label=lbl,shrink=.84)
save('Fig3')
fig,axs=plt.subplots(1,2,figsize=(8,3.1),layout='constrained')
u=parts[parts.K==10]
for i,ax in enumerate(axs):
 for label,v,col,marker in [('Kernel',u.kernel,teal,'o'),('Path',u.path,red,'s'),('Sum',u.gap,blue,'^')]:
  q=(u['T']>=1.8)&(u['T']<=2.2) if i else u['T']>0
  ax.plot(u['T'][q],v[q],color=col,marker=marker,ms=3,lw=1.5,label=label)
 ax.axhline(0,color='0.4',lw=.6);ax.set(xlabel='Insertion duration T',ylabel='Contribution (kPa)')
 ax.set_title(['(a)  Peak difference','(b)  Near the crossover'][i],loc='left')
axs[0].legend(frameon=False);save('Fig6')
fig,axs=plt.subplots(1,2,figsize=(8,3.1),layout='constrained')
for ax,T in zip(axs,[.35,3]):
 t,s,x,b=traces[10,T][19];q=(t>=-1e-9)&(t<=1.5)
 for v,c,l in zip([x,*b,s],['#78538f',red,teal,blue],['Equilibrium','Fast branch','Slow branch','Total']):
  ax.plot(t[q],v[q],c=c,lw=1.7,label=l)
 ax.axhline(0,c='gray',lw=.6);ax.set(xlabel='Time after shutoff / $t_D$',ylabel='OFF − ON (kPa)');ax.set_title(f'T = {T}',loc='left')
axs[0].legend(frameon=False);save('FigS1')
fig,axs=plt.subplots(1,2,figsize=(8,3),layout='constrained')
v=pd.read_csv(d/'verify_pct.csv')
for a,axis in zip(axs,['space','time']):
 for i,k in enumerate(['centre','edge','corner']):
  for j,c in enumerate([teal,red]):
   vals=v[(v.axis==axis)&(v.step==j+1)][k].sort_values()
   a.scatter(i+.22*j+np.linspace(-.065,.065,8),vals,s=14,c=c,label=['First change','Second change'][j] if i==0 else None)
 a.set(yscale='log',ylabel='Absolute change (%)',xticks=[.11,1.11,2.11],xticklabels=['Central','Edge','Last cell'],xlim=(-.4,2.6));a.grid(axis='y',alpha=.2)
 a.set_title('Local mesh refinement' if axis=='space' else 'Time-step refinement',loc='left')
axs[0].legend(frameon=False,fontsize=8);save('FigS2')
p=pd.read_csv(d/'audit.csv').pivot(index='R',columns='T',values='centre')
m=100*(p/p.loc[1]-1);x=p.columns.to_numpy();y=p.index.to_numpy();peak=p.idxmax()
fig,axs=plt.subplots(1,2,figsize=(9.4,4.25))
fig.subplots_adjust(left=.066,right=.984,top=.89,bottom=.31,wspace=.19)
for i,ax in enumerate(axs):
 z=[p,m][i];levels=np.arange(-20,81,5) if i else np.arange(12,39,1)
 f=ax.contourf(x,y,z,levels=levels,cmap='RdBu_r' if i else 'viridis',norm=TwoSlopeNorm(0,-20,80) if i else None)
 ax.scatter(*np.meshgrid(x,y),s=3,color='black' if i else 'white',alpha=.4,linewidths=0)
 if i:
  ax.contour(x,y[1:],m.iloc[1:],levels=[0],colors='#172035',linewidths=1.8)
  ax.text(2.52,16.5,'Weaker',color='#132943',weight='bold',ha='center')
  ax.text(.92,10,'Stronger',color='#482015',weight='bold',ha='center')
 else:
  ax.plot(x,peak,color='#16283e',lw=3);ax.plot(x,peak,'o-',color='#ffad44',mec='#172035',mew=.65,ms=4,lw=1.5,clip_on=False)
  ax.text(1.53,15.5,'Sampled maximum',color='white',weight='bold')
  ax.annotate('',(1.32,11.4),(1.68,15.1),arrowprops={'arrowstyle':'->','color':'white'})
 ax.set(yticks=[1,3,6,9,12,15,19],xticks=[.35,1,1.5,2,2.5,3],xlabel='Insertion duration / $t_D$',ylabel='Relaxation time ratio R')
 ax.set_title(['(a)  Peak additional compression','(b)  Change relative to R = 1'][i],loc='left',weight='bold',fontsize=11,pad=10)
 pos=ax.get_position();cb=fig.colorbar(f,cax=fig.add_axes([pos.x0,.135,pos.width,.032]),orientation='horizontal',ticks=[-20,-10,0,20,40,60,80] if i else [12,16,20,24,28,32,36,38]);cb.set_label(['Central patch peak (kPa)','Relative change (%)'][i])
save('Fig4')
b=pd.read_csv(d/'critical.csv')
fig,(ax,bx)=plt.subplots(1,2,figsize=(9.1,3.65),layout='constrained')
g=b[b.K>0];fixed=b[b.K==0].iloc[0]
ax.axhline(fixed.Tc,color='#a34227',lw=1.5,ls='--')
ax.text(1,2.30,'Fixed base  %.3f'%fixed.Tc,color='#a34227')
ax.plot(g.K,g.Tc,color='#116c78',lw=1.6)
ax.errorbar(g.K,g.Tc,yerr=[g.Tc-g.low,g.high-g.Tc],fmt='o',color='#116c78',ms=5,capsize=3)
for row in g.itertuples():
 if row.K in (1,2,5,10,300):ax.annotate(f'{row.Tc:.3f}',(row.K,row.Tc),xytext=(4,-13),textcoords='offset points',ha='center',fontsize=8)
ax.set(xscale='log',xlim=(.7,510),ylim=(1,2.45),xticks=g.K,xlabel='Dimensionless interface stiffness K',ylabel='Crossover duration / $t_D$')
ax.xaxis.set_major_formatter(mpl.ticker.ScalarFormatter());ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
ax.set_title('(a)  Crossover shifts with stiffness',loc='left',weight='bold',fontsize=10)
bx.axhline(0,c='0.35',lw=.8)
for k,col in [(1,'#375289'),(5,'#11978d'),(10,'#cf8627'),(0,'#a34227')]:
 u=parts[parts.K==k];bx.plot(u['T'],u.gap,'.-',color=col,ms=4,label=f'K = {k}' if k else 'Fixed base')
bx.legend(frameon=False,fontsize=8);bx.set(xlabel='Insertion duration / $t_D$',ylabel='$S_{19}-S_1$ (kPa)',xticks=[.35,1,1.5,2,2.5,3])
bx.set_title('(b)  Difference in peak compression',loc='left',weight='bold',fontsize=10)
for a in (ax,bx):a.grid(axis='y',alpha=.18)
save('Fig5')
