"""Opening cutaway. Extrusion is illustrative. All scalar values come from saved 2D results."""
from pathlib import Path
exec((Path(__file__).parent/'plates.py').read_text(encoding='utf-8-sig').split('fig=plt.figure')[0])
from matplotlib.patches import Polygon, Circle,FancyArrowPatch
from matplotlib.colors import Normalize
fig=plt.figure(figsize=(9,6.12));a=ax(.018,.327,.964,.665)
a.set(xlim=(0,12),ylim=(0,5.64));a.axis('off')
def poly(xy,fc,ec=ink,lw=.85,**kw):a.add_patch(Polygon(xy,closed=True,facecolor=fc,edgecolor=ec,lw=lw,joinstyle='round',**kw))
def arrow(x0,y0,x1,y1,c=ink,lw=1.25,ms=11,**kw):
 a.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle='-|>',mutation_scale=ms,lw=lw,facecolor=c,edgecolor=c,shrinkA=0,shrinkB=0,**kw))
def txt(x0,y0,s,sz=9.4,c=ink,ha='center',bold=False,**kw):
 a.text(x0,y0,s,ha=ha,va='center',fontsize=sz,color=c,weight='bold' if bold else 'normal',**kw)
def block(X,Y,W,H,U,V,c1,c2,c3):
 poly([(X,Y),(X+W,Y),(X+W+U,Y+V),(X+U,Y+V)],c1)
 poly([(X+W,Y-H),(X+W,Y),(X+W+U,Y+V),(X+W+U,Y-H+V)],c2)
 poly([(X,Y-H),(X,Y),(X+W,Y),(X+W,Y-H)],c3)
def spring(u,v,h):
 xs=np.array([0,0,-1,1,-1,1,-1,1,0,0])*.072+u
 ys=np.array([0,.2,.25,.35,.45,.55,.65,.75,.8,1])*h+v
 a.plot(xs,ys,color=ink,lw=1.05,solid_capstyle='round')
title(.036,.949,'a','Ion insertion into a supported film')
fig.text(.958,.949,'Plane-strain extrusion  /  schematic depth',fontsize=9,color=mid,ha='right',va='center')
X=1.02;W=7.22;Y=2.05;H=W/6;U=1.14;V=.62
block(X-.28,1.03,W+.56,.38,U,V,'#ccdae3','#527188','#284660')
txt(X+W/2,.837,'Rigid, impermeable substrate',9.6,'white',bold=True)
for v in [.60,.10]:
 for u in np.linspace(.18,W-.18,7):spring(X+u+U*v,1.03+V*v,1.02)
block(X,Y+H,W,H,U,V,'#ffe8b3','#8dcfc8','white')
pal=LinearSegmentedColormap.from_list('ions',['#183859','#14648b','#26a8aa','#9cdbb4','#fee097','#ed834a'])
norm=Normalize(1600,1950)
xx=np.r_[-x[:0:-1],x]*H+X+W/2;yy=Y+y*H
u=z['onC'][0];c=np.c_[u[:,:0:-1],u]
f=a.pcolormesh(xx,yy,c,shading='gouraud',cmap=pal,norm=norm,zorder=2)
for pts,values in [((np.array([xx,xx+U]),np.array([xx*0+Y+H,xx*0+Y+H+V])),np.vstack([c[-1],c[-1]])),((np.array([yy*0+X+W,yy*0+X+W+U]),np.array([yy,yy+V])),np.vstack([c[:,-1],c[:,-1]]))]:
 a.pcolormesh(*pts,values,shading='gouraud',cmap=pal,norm=norm,zorder=2)
for pts in [[(X,Y),(X+W,Y),(X+W,Y+H),(X,Y+H),(X,Y)],[(X+W,Y),(X+W+U,Y+V),(X+W+U,Y+H+V),(X+W,Y+H)],[(X,Y+H),(X+U,Y+H+V),(X+W+U,Y+H+V)]]:
 a.plot(*zip(*pts),c=ink,lw=.95,zorder=3)
for j,xx0 in enumerate(np.linspace(1.91,8.4,10)):
 v=Y+H+.3
 arrow(xx0,v+.69,xx0,v+.02,'#155785',1.5,11,zorder=5)
 a.scatter(xx0,v+.86,s=72,edgecolor=blue,facecolor='#e4f5ff',lw=1.05,zorder=6)
 txt(xx0,v+.856,'−',9.5,blue,bold=True,zorder=7)
txt(5.14,4.84,'Inward ion flux during insertion',10,blue,bold=True)
for side in [-1,1]:
 arrow(4.63+side*.77,2.62,4.63+side*1.58,2.62,'white',1.65,11,zorder=4)
 arrow(4.63+side*3.37,2.62,4.63+side*2.31,2.62,'#ffe892',2,12,zorder=4)
txt(4.63,2.62,'Swelling',9.1,'white',bold=True,zorder=6)
a.annotate('',(.76,Y),(.76,Y+H),arrowprops=dict(arrowstyle='<->',lw=.9,color=ink))
txt(.52,2.65,'L',10,bold=True)
a.plot([8.83,9.63,9.83],[3.61,4.02,4.02],color=ink,lw=.85,zorder=6)
txt(9.92,4.02,'Free surface',9.1,ha='left',bold=True)
a.plot([8.81,9.5,9.83],[2.62,2.78,2.78],color=ink,lw=.85,zorder=6)
txt(9.92,2.78,'Free edge',9.1,ha='left',bold=True)
a.plot([8.04,9.47,9.83],[1.54,1.61,1.61],c=ink,lw=.85,zorder=5)
txt(9.92,1.74,'Elastic restraint',9.1,ha='left',bold=True)
txt(9.92,1.41,'K = kL/E$_∞$',9,ha='left')
txt(2.5,.30,'Concentration at shutoff (mol m$^{-3}$)',8.8,bold=True)
cb=fig.colorbar(f,cax=fig.add_axes([.385,.365,.324,.012]),orientation='horizontal',ticks=[1600,1700,1800,1900,1950]);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=7.8,pad=1)
fig.text(.765,.366,'ON   /   K = 10, R = 19',fontsize=8.7,color=mid,va='center')
title(.037,.292,'b','Feedback relieves compression');title(.531,.292,'c','Feedback increases compression')
for i,(lab,j) in enumerate([('At shutoff',0),('After 0.43 $t_D$',1)]):
 b=ax(.091+.493*i,.085,.378,.154)
 xm=(x[:-1]+x[1:])/2
 s=(z['offS'][j,-1]-z['onS'][j,-1])*1000
 b.axhline(0,c=ink,lw=.7)
 b.fill_between(xm,s,0,where=s<0,color='#94cce1',alpha=.8,interpolate=True)
 b.fill_between(xm,s,0,where=s>=0,color='#ffb16e',alpha=.8,interpolate=True)
 b.plot(xm,s,color=[blue,warm][i],lw=1.9)
 b.set(xlim=(0,3),xticks=[0,1,2,3],ylim=[(-215,32),(-9,82)][i],xlabel='Centre to edge, x/L',ylabel='OFF − ON (kPa)')
 b.text(.06,.80 if i else .48,lab,transform=b.transAxes,fontsize=8.7,color=ink,weight='bold')
save(1)


