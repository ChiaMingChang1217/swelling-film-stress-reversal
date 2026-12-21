"""Small-strain plane strain. Half strip. Strain units OM*CS/3, stress E*OM*CS/3."""
import numpy as np
from scipy.sparse import coo_matrix,kron,eye,diags,bmat,csr_matrix
from scipy.sparse.linalg import splu
F=96485.33212;CV=2.4e8;OM=49e-6;NU=.4
E=-(-.153)*3*(1-NU)*F/OM; KT=F*F/CV
KE=2*E*OM*OM/(9*(1-NU));KM=KT-KE
def solve(n,T,R,on,dt=.01,W=3,roller=False,rest=2,ref=1,lump=False,kappa=None,smooth=True,c0=1500.,law="full"):
 def grid(w,lower):
  assert n%8==0
  if smooth:
   # Exact patch faces. Cosine-ramped element widths over 3/8 thickness.
   count=round(.375*n*2*ref/(1+ref))
   widths=(1/ref+(1-1/ref)*(.5-.5*np.cos(np.pi*(np.arange(count)+.5)/count)))
   ramp=.125+.375*np.cumsum(widths)/widths.sum()
   a=np.r_[np.linspace(0,.125,n*ref//8+1),ramp[:-1],.5]
   return np.r_[a[:-1] if lower else [],np.linspace(.5 if lower else 0,w-.5,round(n*(w-.5-(.5 if lower else 0)))+1),w-a[-2::-1]]
  base=np.arange(n*w+1)/n
  return np.r_[np.concatenate([np.linspace(a,a+1/n,ref if a>=w-.125 or (lower and a<.125) else 1,endpoint=False) for a in base[:-1]]),w]
 xx=grid(W,False);zz=grid(1,True);nx=len(xx)-1;nz=len(zz)-1;X,Z=np.meshgrid(xx,zz);x=X.ravel();z=Z.ravel();N=len(x)
 i=np.arange(N).reshape(X.shape)[:-1,:-1].ravel();j=i+nx+1
 tri=np.tile(np.c_[i,i+1,j,j+1],(4,1))
 m=len(tri);idx=np.arange(m).repeat(4)
 def op(d):return coo_matrix((np.repeat(d,len(i),axis=0).ravel(),(idx,tri.ravel())),shape=(m,N)).tocsr()
 pts=[(u,v) for u in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)) for v in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3))]
 dx=op([[n*(v-1),n*(1-v),-n*v,n*v] for u,v in pts]);dz=op([[n*(u-1),-n*u,n*(1-u),n*u] for u,v in pts]);P=op([[(1-u)*(1-v),u*(1-v),(1-u)*v,u*v] for u,v in pts])
 hx=np.tile(np.diff(xx),nz);hz=np.repeat(np.diff(zz),nx);area=hx*hz
 dx=diags(np.tile(1/(n*hx),4))@dx;dz=diags(np.tile(1/(n*hz),4))@dz
 Q=diags(np.tile(area/4,4));Q4=kron(eye(4),Q,format='csr')
 B=bmat([[dx,None],[None,dz],[0*dx,None],[dz,dx]],format='csr')
 free=np.r_[(z>0)&(x>0)&((x<W) if roller else True),z>0];spring=csr_matrix((2*N,2*N))
 if kappa is not None:
  assert kappa>0
  free=np.r_[(x>0)&((x<W) if roller else True),np.ones(N,dtype=bool)]
  ids=np.arange(nx);ds=np.diff(xx)*kappa/6
  edge=coo_matrix((np.r_[2*ds,ds,ds,2*ds],(np.r_[ids,ids,ids+1,ids+1],np.r_[ids,ids+1,ids,ids+1])),shape=(N,N))
  spring=kron(eye(2),edge,format='csr')
 B=B[:,free];spring=spring[free][:,free]
 C=np.eye(4)/(1+NU);C[:3,:3]+=NU/((1+NU)*(1-2*NU));C[3,3]/=2
 D=kron(C,eye(m),format='csr');L=kron(np.array([[1],[1],[1],[0]]),P,format='csr')
 mass=P.T@Q@P;K=dx.T@Q@dx+dz.T@Q@dz
 if lump:mass=diags(np.asarray(mass.sum(1)).ravel()).tocsr()
 beta=E*OM**2/(9*KT);tau=np.array([12/(1+R),12*R/(1+R)]);w=(1/.35-1)/2
 a=1/(1+dt/tau);G=1+w*a.sum()
 mat=bmat([[G*B.T@Q4@D@B+spring,-G*B.T@Q4@D@L,None],[None,mass,dt*K],[on*beta*G*L.T@Q4@D@B,-KM/KT*mass-on*beta*G*L.T@Q4@D@L,mass]],format='csc')
 lu=splu(mat);state=np.zeros((2,4*m));c=np.zeros(N);nf=B.shape[1];load=np.zeros(N);load[z==1]=(np.r_[0,np.diff(xx)]+np.r_[np.diff(xx),0])/2
 left=(X[:-1,:-1]<.125)&(Z[:-1,:-1]>=.875);right=(X[:-1,:-1]>=W-.125)&(Z[:-1,:-1]>=.875);wt=area.reshape(nz,nx)
 def avg(mask):return (field[mask]*wt[mask]).sum()/.125**2
 assert np.allclose([wt[left].sum(),wt[right].sum()],[.125**2]*2)
 U=B.T@Q4;V=L.T@Q4;vol=np.asarray(mass.sum(0)).ravel()
 assert np.isclose(round(T/dt)*dt,T)
 cs=CV*.1/F;rt=8.314462618*298.15
 assert c0>rt/KM and law in ['linear','log','full','mobility']
 useM=law in ['full','mobility'];useLog=law in ['full','log']
 Xd=dx.T@Q;Zd=dz.T@Q;Pt=P.T@Q;H=G*(D@B);J=G*(D@L)
 y=np.zeros(nf+2*N)
 history=[];maps=[];stress0=E*OM*CV*.1/F/3000
 for k in range(1,round((T+rest)/dt)+1):
  old=D@(w*(a[0]*state[0]+a[1]*state[1]))
  rhs=np.r_[U@old,mass@c+dt*load*(k<=round(T/dt))/T,on*beta*(V@old)]
  for it in range(60):
   cg=P@y[nf:nf+N]*cs/c0
   if cg.min()<=-1:raise ValueError("nonpositive quadrature concentration")
   eta=y[nf+N:]
   residual=rhs-mat@y
   if useM:residual[nf:nf+N]-=dt*(Xd@(cg*(dx@eta))+Zd@(cg*(dz@eta)))
   if useLog:residual[nf+N:]+=Pt@(rt/(KT*cs)*(np.log1p(cg)-cg))
   delta=lu.solve(residual)
   error=np.max(abs(delta))
   if error<1e-10:break
   alpha=1/(1+max(0,cg.max())*.65) if useM else 1
   y+=alpha*delta
  else:raise RuntimeError(('nonlinear iteration',k,error))
  assert c0+cs*y[nf:nf+N].min()>0
  c=y[nf:nf+N];eps=B@y[:nf]-L@c;stress=(G*(D@eps)-old)[:m]*stress0
  state=a[:,None]*state+(1-a[:,None])*eps
  field=stress.reshape(4,nz,nx).mean(0)
  history.append([k*dt-T,field[-1,0],field[-1,-1],vol@c/W-min(k*dt/T,1),c.min(),avg(left),avg(right),x[c.argmin()],z[c.argmin()],vol@np.maximum(-c,0)/W,(P@c).min(),it,error,c0+cs*c.min()])
  if k in [round((T+s)/dt) for s in (0,.3,.5,1)]:maps.append(field)
 hist=np.array(history);assert np.max(abs(hist[:,3]))<1e-7 and np.isfinite(hist).all()
 return hist,np.array(maps),xx,zz
