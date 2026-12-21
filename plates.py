"""Revised main figures. Run after check.py. All displayed fields are archived FE data."""
from check import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.ticker import ScalarFormatter,NullLocator
from matplotlib.lines import Line2D
import sys
folder=base/'plates';folder.mkdir(exist_ok=True)
ink='#102b42';blue='#196098';sea='#008478';warm='#c14c29';gold='#f2ab36';fog='#dfE7eb';mid='#476276'
div=LinearSegmentedColormap.from_list('field',['#15395f','#23699a','#66b6c1','#f8f7f0','#f5bd74','#d35630','#841c38'])
seq=LinearSegmentedColormap.from_list('stress',['#152942','#18517a','#16878a','#6bb989','#e6da72','#ffba4d'])
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9.3,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.75,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':mid,'xtick.major.size':3,'ytick.major.size':3,'axes.titleweight':'bold','axes.titlesize':10.8,'axes.labelpad':3,'legend.frameon':False,'legend.fontsize':8.6,'lines.linewidth':1.8,'mathtext.default':'regular'})
def title(x,y,l,t):
 fig.text(x,y,l,color='white',fontweight='bold',va='center',ha='center',fontsize=9.5,bbox=dict(boxstyle='round,pad=.21',facecolor=ink,edgecolor='none'))
 fig.text(x+.024,y,t,fontweight='bold',va='center',fontsize=10.6)
def save(i):
 for ext,dpi in [('view.png',120),('pdf',600),('png',600)]:
  if 'quick' not in sys.argv or ext=='view.png':fig.savefig(folder/f'Fig{i}.{ext}',dpi=dpi)
 plt.close(fig)
def bar(f,rect,ticks,label):
 cb=fig.colorbar(f,cax=fig.add_axes(rect),orientation='horizontal',ticks=ticks);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=8,pad=1);cb.set_label(label,fontsize=9,labelpad=2)
def ax(x,y,w,h):return fig.add_axes([x,y,w,h])
def grid(a):a.grid(axis='y',color=fog,lw=.65);a.set_axisbelow(True)
def note(a,x,y,v,c=ink,**kw):a.text(x,y,v,ha='center',va='center',fontsize=8.6,color=c,**kw)
z=np.load(d/'fields.npz');x=z['x'];y=z['y'];df=pd.read_csv(d/'audit.csv')
hist=np.load(d/'histories.npz')
def data(k,T,r):
 row=cases[(cases.K==k)&(cases['T']==T)&(cases.R==r)].iloc[0]
 t,u,v=hist[str(int(row.id))][:,:3].T
 return t,u-v
fig=plt.figure(figsize=(8.5,5.35))
title(.039,.95,'a','Supported swelling film');fig.text(.963,.95,'Plane strain   /   equal ion dose',ha='right',va='center',fontsize=9,color=mid)
a=ax(.023,.475,.95,.43);a.set(xlim=(-3.46,3.46),ylim=(-.60,1.65),aspect='equal');a.axis('off')
a.add_patch(Rectangle((-3,0),3,1,fc='#eff5f6',ec='none'))
a.add_collection(LineCollection([[(-v,0),(-v,1)] for v in x]+[[(-3,v),(0,v)] for v in y],colors='#7694a5',linewidths=.28))
im=a.pcolormesh(x,y,z['onS'][0],cmap=seq,vmin=-14,vmax=1,shading='flat',edgecolors='face',linewidth=.04)
a.add_patch(Rectangle((-3,0),6,1,fill=False,ec=ink,lw=1.1))
a.plot([0,0],[0,1.08],ls='--',color='white',lw=1)
for xx in np.linspace(-2.9,2.9,19):
 a.annotate('',(xx,1.01),(xx,1.31),arrowprops=dict(arrowstyle='-|>',color=blue,lw=1,mutation_scale=9))
for xx in np.linspace(-2.85,2.85,17):
 a.plot(xx+np.array([0,0,-.046,.046,-.046,.046,0,0]),[0,-.04,-.08,-.12,-.16,-.20,-.24,-.28],lw=.8,color=mid)
a.add_patch(Rectangle((-3,-.37),6,.09,hatch='////',fc='#e6eef1',ec=mid,lw=.6))
note(a,0,1.47,'Prescribed inward flux on a traction-free surface',blue,weight='bold')
note(a,0,-.515,'Elastic support  ·  impermeable base',ink,weight='bold')
note(a,-1.48,.5,'Finite-element mesh',ink,bbox=dict(fc='white',ec='none',pad=2.4))
note(a,1.4,.5,'Feedback ON at shutoff','white',weight='bold',bbox=dict(fc=ink,alpha=.81,ec='none',pad=2.4))
a.annotate('',(-3.16,0),(-3.16,1),arrowprops=dict(arrowstyle='<->',color=ink))
note(a,-3.29,.5,'L',weight='bold');note(a,3.14,.5,'Free edge',rotation=90)
for xx,tag in [(.0625,'A'),(2.9375,'B')]:
 a.add_patch(Rectangle((xx-.0625,.875),.125,.125,fc='none',ec='white',lw=1.9))
 a.add_patch(Rectangle((xx-.0625,.875),.125,.125,fc='none',ec=ink,lw=.6))
 note(a,xx,.737,tag,ink,weight='bold',bbox=dict(boxstyle='circle,pad=.13',fc='white',ec=ink,lw=.5))
bar(im,[.61,.43,.30,.016],[-14,-10,-6,-2,1],'In-plane stress (MPa)')
fig.text(.063,.412,'A   Upper centre      B   Upper edge',fontsize=9,weight='bold')
fig.text(.063,.375,'Patch side  L/8     •     Full width  6L',fontsize=8.9,color=mid)
title(.04,.295,'b','Equal uptake');title(.535,.295,'c','Equal mean relaxation time')
a=ax(.101,.088,.354,.158);grid(a)
for T,col in [(.35,warm),(3,blue)]:
 a.plot([0,T,T,T+5],[1/T,1/T,0,0],color=col,label=f'T = {T:g}',lw=2)
a.set(xlabel='Time / $t_D$',ylabel='Scaled flux',xticks=[0,2,4,6,8],xlim=(-.12,8),ylim=(-.14,3.08));a.legend(loc='upper right',borderaxespad=0)
a=ax(.625,.088,.326,.158)
for yy,r,c in [(1,1,blue),(0,19,warm)]:
 ts=np.array([12/(1+r),12*r/(1+r)])
 a.plot(ts,[yy,yy],color=c);a.scatter(ts,[yy]*2,c=c,s=48,zorder=4)
 for xx in set(ts):note(a,xx,yy+.30,f'{xx:g}',c,weight='bold')
a.axvline(6,ymax=.68,color=mid,ls=':',lw=1);a.set(yticks=[0,1],yticklabels=['R = 19','R = 1'],xticks=[0,3,6,9,12],xlim=(-.1,12.2),ylim=(-.29,1.6),xlabel='Branch relaxation time / $t_D$')
save('S3')
fig=plt.figure(figsize=(8.5,5.2))
for i,T in enumerate([.35,3]):
 xx=.092+.482*i;title(xx-.055,.95,'ab'[i],['Fast insertion   ·   T = 0.35','Slow insertion   ·   T = 3'][i])
 a=ax(xx,.585,.388,.295);a.axvspan(-.12,0,color='#e2eaef');grid(a);a.axhline(0,c=ink,lw=.8)
 for r,c in [(1,blue),(19,warm)]:
  t,v=data(10,T,r);ix=np.argmax(np.where(t>=-1e-9,v,-np.inf))
  a.plot(t,v,c=c,label=f'R = {r}');a.scatter(t[ix],v[ix],c=c,s=35,edgecolors='w',lw=.8,zorder=4)
  a.annotate(f'{v[ix]:.1f}',(t[ix],v[ix]),xytext=(0,7 if (r==19)^bool(i) else -20),textcoords='offset points',ha='center',color=c,fontsize=9,weight='bold')
 a.set(xlim=(-.12,1.6),ylim=[(-215,82),(-12,22)][i],ylabel='OFF − ON (kPa)',xlabel='Time from shutoff / $t_D$')
 a.legend(loc='lower right',ncol=2,columnspacing=1)
 title(xx-.055,.425,'cd'[i],f'Rest response   ·   R = {[1,19][i]}')
 a=ax(xx,.195,.388,.185)
 ts=np.sort(df['T'].unique());v=[]
 for T in ts:
  t,s=data(10,T,[1,19][i]);q=(t>=-1e-9)&(t<=1.201);v.append(s[q])
 f=a.contourf(t[q],ts,v,levels=np.linspace(-40,40,41),extend='min',cmap=div)
 a.contour(t[q],ts,v,levels=[0],colors=ink,linewidths=1.2)
 a.plot(t[q][np.argmax(v,axis=1)],ts,'o-',c='white',ms=2,lw=1.2)
 a.set(xlim=(0,1.2),ylabel='Duration T',yticks=[.35,1.5,3],xticks=[0,.3,.6,.9,1.2])
fig.text(.523,.119,'Time after shutoff / $t_D$',ha='center',fontsize=9)
bar(f,[.27,.076,.48,.019],[-40,-20,0,20,40],'Central stress difference (kPa)')
save(2)

fig=plt.figure(figsize=(8.5,5.25))
for i,(key,label,scale) in enumerate([('C','Concentration difference (mol m$^{-3}$)',1),('S','Stress difference (kPa)',1000)]):
 left=.085+.489*i;vals=scale*(z['off'+key]-z['on'+key])
 lim=[12,200][i]
 for j,(bottom,txt) in enumerate([(.733,'Shutoff'),(.47,'After 0.43 $t_D$')]):
  title(left+.006,bottom+.226,'abcd'[j*2+i],('ΔC   /   ' if not i else 'Δσ$_{xx}$   /   ')+txt)
  a=ax(left,bottom,.385,.199)
  f=a.pcolormesh(x,y,vals[j],cmap=div,vmin=-lim,vmax=lim,shading='flat' if i else 'gouraud')
  xx,yy=((x[:-1]+x[1:])/2,(y[:-1]+y[1:])/2) if i else (x,y)
  a.contour(xx,yy,vals[j],levels=[0],colors=ink,linewidths=.8)
  a.add_patch(Rectangle((0,.875),.125,.125,fc='none',ec='k',lw=1))
  a.set(ylabel='z/L',yticks=[0,.5,1],xticks=[0,1,2,3],aspect='equal')
  if j==0:a.set_xticklabels([])
  else:a.set_xlabel('x/L',labelpad=-1)
 bar(f,[left,.377,.385,.015],np.linspace(-lim,lim,5),label)
 title(left-.045,.256,'ef'[i],'Centreline' if not i else 'First element column')
 a=ax(left,.087,.385,.126);a.axhline(0,lw=.65,color=mid);grid(a)
 for j,c in enumerate([blue,warm]):a.plot(yy,vals[j,:,0],c=c,label=['Shutoff','Rest'][j])
 a.set(xlim=(0,1),xticks=[0,.25,.5,.75,1],xlabel='Base to surface, z/L',ylabel=['mol m$^{-3}$','kPa'][i])
 if not i:fig.legend(*a.get_legend_handles_labels(),ncol=2,loc='center',bbox_to_anchor=(.372,.255),columnspacing=.65,handlelength=1.2,fontsize=8)
save(3)
p=df.pivot(index='R',columns='T',values='centre');m=100*(p/p.loc[1]-1)
fig=plt.figure(figsize=(8.5,5.55))
for i,zz in enumerate([p,m]):
 left=.083+.49*i;title(left-.046,.955,'ab'[i],['Peak additional compression','Change relative to R = 1'][i]);a=ax(left,.483,.383,.413)
 f=a.contourf(p.columns,p.index,zz,levels=np.arange(-20,81,5) if i else np.arange(14,39,1),cmap=div if i else seq,norm=TwoSlopeNorm(0,-20,80) if i else None)
 a.scatter(*np.meshgrid(p.columns,p.index),s=2,color=ink if i else 'white',alpha=.46,lw=0)
 if i:
  a.contour(p.columns,p.index[1:],m.iloc[1:],levels=[0],colors=ink,linewidths=1.7)
  note(a,2.57,16.7,'Weaker',ink,weight='bold')
  note(a,.83,12,'Stronger','white',weight='bold',bbox=dict(facecolor='#772636',edgecolor='none',alpha=.8,pad=2))
 else:
  a.plot(p.columns,p.idxmax(),color=ink,lw=3)
  a.plot(p.columns,p.idxmax(),'o-',color='#ffbf49',ms=3.7,mec=ink,mew=.7,lw=1.4,clip_on=False)
  note(a,2.06,14.9,'Sampled maximum','white',weight='bold')
  a.annotate('',(1.35,11),(1.72,14.3),arrowprops=dict(arrowstyle='->',color='w'))
 a.set(xlim=(.35,3),xticks=[.35,1,1.5,2,2.5,3],yticks=[1,5,10,14,19],ylabel='Time ratio R',xlabel='Insertion duration T',label=None)
 bar(f,[left,.385,.383,.017],[-20,0,20,40,60,80] if i else [14,20,26,32,38],['Peak (kPa)','Relative change (%)'][i])
 title(left-.046,.27,'cd'[i],['Response across spectra','Sign change at long durations'][i])
 a=ax(left,.084,.383,.145);grid(a)
 if not i:
  for T,c in zip([.35,1,2,3],[warm,gold,sea,blue]):
   a.plot(p.index,p[T],color=c);a.plot(p[T].idxmax(),p[T].max(),'o',c=c,ms=4)
   a.text(19.42,p[T].iloc[-1],f'{T:g}',color=c,fontsize=8,va='center',weight='bold')
  a.set(ylabel='Peak (kPa)',xlabel='Time ratio R',xticks=[1,5,10,14,19],xlim=(.5,22),ylim=(11,40))
 else:
  a.axhline(0,lw=.7,c=ink,xmax=.89)
  for r,c in zip([6,10,14,19],[sea,blue,gold,warm]):
   a.plot(p.columns,m.loc[r],color=c,label=f'{r}')
   a.text(3.04,m.loc[r].iloc[-1]+(1.8 if r==6 else -1 if r==10 else 0),str(r),color=c,fontsize=7.4,weight='bold',va='center')
  a.set(xlim=(1.8,3.17),ylim=(-21,21),xticks=[1.8,2.2,2.6,3],xlabel='Insertion duration T',ylabel='Change (%)')
save(4)
b=pd.read_csv(d/'critical.csv');u=pd.read_csv(d/'exchange.csv');g=b[b.K>0];fixed=b[b.K==0].iloc[0]
fig=plt.figure(figsize=(8.5,4.9))
title(.042,.954,'a','Interfacial restraint');title(.536,.954,'b','Crossover at equal peaks')
a=ax(.098,.53,.37,.356);grid(a);a.axhline(fixed.Tc,color=warm,ls='--',lw=1.4);note(a,4.7,2.355,'Fixed base  2.261',warm,weight='bold')
a.plot(g.K,g.Tc,color=sea);a.errorbar(g.K,g.Tc,yerr=[g.Tc-g.low,g.high-g.Tc],fmt='o',color=sea,ms=4,capsize=3)
for v in g.itertuples():
 if v.K in [1,2,5,10,300]:a.annotate(f'{v.Tc:.3f}',(v.K,v.Tc),xytext=(8,-13),textcoords='offset points',ha='center',fontsize=8)
a.set(xscale='log',xlim=(.733,560),ylim=(.94,2.46),xticks=g.K,xlabel='Interface stiffness K',ylabel='Crossover duration')
a.xaxis.set_major_formatter(ScalarFormatter());a.xaxis.set_minor_locator(NullLocator())
a=ax(.58,.53,.375,.356);grid(a);a.axhline(0,c=ink,lw=.8)
for k,c in [(1,blue),(5,sea),(10,gold),(0,warm)]:
 v=u[u.K==k];a.plot(v['T'],v.gap,'.-',color=c,ms=4,label=f'K = {k}' if k else 'Fixed')
a.legend(ncol=2,fontsize=7.7,columnspacing=.8,handlelength=1.3)
a.set(xlabel='Insertion duration T',ylabel='$S_{19}-S_1$ (kPa)',xticks=[.35,1,1.5,2,2.5,3])
title(.042,.385,'c','The sign change can precede shutoff');fig.text(.956,.385,'T = 3    /    R = 1',ha='right',va='center',fontsize=9)
a=ax(.101,.093,.852,.228);a.axvspan(-.55,0,color='#eaf0f5');a.axhline(0,color=ink,lw=.8);a.axvline(0,c=mid,lw=.8)
for k,c in [(1,blue),(10,gold),(0,warm)]:
 t,s=data(k,3,1);a.plot(t,s,c=c,label=f'K = {k}' if k else 'Fixed');ix=np.where((s[:-1]<0)&(s[1:]>=0))[0][-1];t0=t[ix]-s[ix]*.005/(s[ix+1]-s[ix]);a.scatter(t0,0,s=35,edgecolors='white',color=c,zorder=5)
a.set(xlim=(-.55,.52),ylim=(-17,31),xlabel='Time from shutoff / $t_D$',ylabel='OFF − ON (kPa)')
a.legend(loc='upper left',ncol=3,handlelength=1.3,columnspacing=.8);note(a,-.353,-6,'−0.360',blue,weight='bold');note(a,-.1,11,'Insertion',mid);note(a,.094,21,'Rest',mid)
save(5)

fig=plt.figure(figsize=(8.5,5.1))
title(.04,.949,'a','Ordered relaxation kernels');title(.529,.949,'b','Bounds on the kernel effect')
a=ax(.088,.601,.38,.272);grid(a);l=np.linspace(0,12,500)
for r,c in [(1,blue),(19,warm)]:
 ts=np.array([12/(1+r),12*r/(1+r)])
 a.plot(l,w*np.exp(-l[:,None]/ts).sum(axis=1),c=c,label=f'R = {r}')
a.axvspan(8,12,fc='#e6eef2',alpha=.75);a.axvline(8,ymax=.78,color=mid,ls=':',lw=1)
a.plot(8.77985,2*w*np.exp(-8.77985/6),'o',c=ink,ms=4)
a.annotate('8.78',(8.78,.43),(9.5,.88),arrowprops=dict(arrowstyle='-',color=ink),fontsize=8.5)
a.legend(loc='upper right',ncol=2,columnspacing=1,handlelength=1.5,fontsize=8);a.set(xlabel='Lag / $t_D$',ylabel='Relaxing modulus / $E_∞$',xlim=(0,12),ylim=(0,2.1))
a=ax(.579,.601,.376,.272);a.axvline(0,c=mid,ls=':',lw=1)
u=u[u.K==10]
for i,t in enumerate([.35,2,3]):
 f=u[u['T']==t].iloc[0]
 for j,r in enumerate([1,19]):
  lo,hi=f[f'low{r}'],f[f'high{r}'];cc=[blue,warm][j];yy=2-i+.12-.24*j
  a.plot([lo,hi],[yy]*2,'|-',c=cc,lw=2,ms=7,label=f'Path {r}' if i==0 else None)
a.legend(loc='lower right',fontsize=8)
a.set(xlabel='Bounded peak change (kPa)',ylabel='Duration T',yticks=[0,1,2],yticklabels=['3','2','0.35'],ylim=(-.35,2.45),xlim=(-3.1,10.7))
title(.04,.441,'c','Exchange of kernel and path');title(.529,.441,'d','Cancellation near the crossover')
for i in range(2):
 a=ax(.088+.491*i,.096,.378,.273);grid(a)
 for label,v,col,marker in [('Kernel',u.kernel,sea,'o'),('Path',u.path,warm,'s'),('Sum',u.gap,ink,'^')]:
  q=(u['T']>=1.8)&(u['T']<=2.2) if i else u['T']>0
  a.plot(u['T'][q],v[q],color=col,marker=marker,ms=3.5,lw=1.6,label=label)
 a.axhline(0,color=mid,lw=.85)
 if not i:a.legend(loc='upper right');a.axvspan(1.8,2.2,color='#e1e9ee',zorder=-1);a.set_xticks([.35,1,1.5,2,2.5,3])
 else:a.axvspan(1.99,2,color='#e1e9ee',zorder=-1);a.set_xticks([1.8,1.9,2,2.1,2.2])
 a.set(xlabel='Insertion duration T',ylabel='Contribution (kPa)')
save(6)



