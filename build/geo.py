# Authoring frame: x = east (m), s = south (m), z = up. Plan units e,s are multiplied by K.
import numpy as np
K=1.04
MAT={} ; OUT={}
def mat(n,col,rough=.6,metal=0,tex=None,nrm=None,uv=1.,ns=1.,emit=0,kind='std',side=0): MAT[n]=dict(col=col,rough=rough,metal=metal,tex=tex,nrm=nrm,uv=uv,ns=ns,emit=emit,kind=kind,side=side)
SHELL={'wall','ceil','herr','oakf','carpet','map','quartz','rib','jute'}
SUB={'trim':.26,'cab':.11,'door':.2,'frameb':.3,'framew':.3,'fairy':9,'steel':.16,'shut':.4,'blind':.5,'cap':9,'needle':9,'leaf':9,'bark':9,'glass':9,'rad':.3,'iron':.25,'chrome':.25}
def subdiv(V,N,U,F,L):
    for _ in range(14):
        P=V[F];e=np.stack([np.linalg.norm(P[:,1]-P[:,0],axis=1),np.linalg.norm(P[:,2]-P[:,1],axis=1),np.linalg.norm(P[:,0]-P[:,2],axis=1)],1);k=e.argmax(1);big=e.max(1)>L
        if not big.any(): break
        T=F[big];r=np.arange(len(T));k=k[big];a,b,c=T[r,k],T[r,(k+1)%3],T[r,(k+2)%3];ed=np.sort(np.c_[a,b],1);un,inv=np.unique(ed,axis=0,return_inverse=True);inv=inv.ravel();m=len(V)+inv
        V=np.vstack([V,(V[un[:,0]]+V[un[:,1]])/2]);n=N[un[:,0]]+N[un[:,1]];N=np.vstack([N,n/np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)]);U=np.vstack([U,(U[un[:,0]]+U[un[:,1]])/2]);F=np.vstack([F[~big],np.c_[a,m,c],np.c_[m,b,c]])
    return V,N,U,F
def add(m,V,N,F,UV=None,lm=True):
    lm=m in SHELL
    V=np.asarray(V,float);N=np.asarray(N,float);F=np.asarray(F,int)
    N=N/np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1e-9)
    # to final frame (x, z, s): right handed, y up
    V=V[:,[0,2,1]];N=N[:,[0,2,1]]
    a,b,c=V[F[:,0]],V[F[:,1]],V[F[:,2]]; cr=np.cross(b-a,c-a); ok=np.linalg.norm(cr,axis=1)>1e-10; F=F[ok];cr=cr[ok]
    fl=(cr*(N[F].sum(1))).sum(1)<0; F[fl]=F[fl][:,[0,2,1]]
    if UV is None:
        ax=np.abs(N).argmax(1); UV=np.where((ax==0)[:,None],V[:,[2,1]],np.where((ax==1)[:,None],V[:,[0,2]],V[:,[0,1]]))
    UV=np.asarray(UV,float)
    if not lm and len(F) and MAT[m]['kind']=='std' and not m.startswith('p_'): V,N,UV,F=subdiv(V,N,UV,F,SUB.get(m,.085))
    OUT.setdefault((m,lm),[]).append((V,N,UV/MAT[m]['uv'],F))
def box(x0,s0,z0,x1,s1,z1,m,b=.004,skip='',lm=True,R=None,c=None):
    lo=np.minimum([x0,s0,z0],[x1,s1,z1]);hi=np.maximum([x0,s0,z0],[x1,s1,z1]); d=hi-lo; b=min(b,d.min()*.45); long=int(d.argmax())
    V=[];N=[];U=[];F=[];idx={}
    for ax in range(3):
        for sg in (0,1):
            key='WE NS BT'.replace(' ','')[ax*2+sg]
            u,v=[k for k in range(3) if k!=ax]
            if v==long: u,v=v,u
            ids=[]
            for (p,q) in ((0,0),(1,0),(1,1),(0,1)):
                P=np.zeros(3);P[ax]=(lo,hi)[sg][ax];P[u]=lo[u]+b if p==0 else hi[u]-b;P[v]=lo[v]+b if q==0 else hi[v]-b
                n=np.zeros(3);n[ax]=2*sg-1; ids.append(len(V));cor=[0]*3;cor[u]=p;cor[v]=q;cor[ax]=sg;idx[(ax,tuple(cor))]=len(V);V.append(P);N.append(n);U.append((P[u],P[v]))
            if key not in skip: F+=[(ids[0],ids[1],ids[2]),(ids[0],ids[2],ids[3])]
    if b>0 and not skip:
        for ax in range(3):
            o=[k for k in range(3) if k!=ax]
            for i in (0,1):
                for j in (0,1):
                    c0=[0]*3;c0[o[0]]=i;c0[o[1]]=j;c1=list(c0);c1[ax]=1
                    a,bb,cc,dd=idx[(o[0],tuple(c0))],idx[(o[0],tuple(c1))],idx[(o[1],tuple(c1))],idx[(o[1],tuple(c0))];F+=[(a,bb,cc),(a,cc,dd)]
        for cr in np.ndindex(2,2,2): F.append(tuple(idx[(ax,cr)] for ax in range(3)))
    V=np.array(V);N=np.array(N)
    if R is not None: c=np.array(c);V=(V-c)@R.T+c;N=N@R.T
    add(m,V,N,F,U,lm)
def B(e0,s0,z0,e1,s1,z1,m,b=.004,**k): box(e0*K,s0*K,z0,e1*K,s1*K,z1,m,b,**k)
def rotz(a): c,s=np.cos(a),np.sin(a); return np.array([[c,-s,0],[s,c,0],[0,0,1]])
def grid(P,m,lm=True,uv=None,closeu=False,closev=False,flip=False):
    P=np.asarray(P,float);nu,nv=P.shape[:2]
    du=np.gradient(P,axis=0) if not closeu else (np.roll(P,-1,0)-np.roll(P,1,0)); dv=np.gradient(P,axis=1) if not closev else (np.roll(P,-1,1)-np.roll(P,1,1))
    N=np.cross(du,dv).reshape(-1,3); N=-N if flip else N
    bad=np.linalg.norm(N,axis=1)<1e-9
    if bad.any(): N[bad]=(P.reshape(-1,3)[bad]-P.reshape(-1,3).mean(0))
    I=np.arange(nu*nv).reshape(nu,nv); A=I if not closeu else np.vstack([I,I[:1]]); A=A if not closev else np.hstack([A,A[:,:1]])
    q=np.stack([A[:-1,:-1],A[1:,:-1],A[1:,1:],A[:-1,1:]],-1).reshape(-1,4); add(m,P.reshape(-1,3),N,np.vstack([q[:,:3],q[:,[0,2,3]]]),None if uv is None else np.asarray(uv).reshape(-1,2),lm)
def lathe(x,s,prof,m,n=16,lm=False):
    a=np.linspace(0,2*np.pi,n,endpoint=False); pr=np.array(prof,float); P=np.stack([x+pr[:,0,None]*np.cos(a),s+pr[:,0,None]*np.sin(a),np.repeat(pr[:,1,None],n,1)],-1)
    # keep hard edges readable: outward normals
    d=np.gradient(pr,axis=0); nr=np.stack([d[:,1],-d[:,0]],-1); nr[np.linalg.norm(nr,axis=1)<1e-9]=(0,1)
    N=np.stack([nr[:,0,None]*np.cos(a),nr[:,0,None]*np.sin(a),np.repeat(nr[:,1,None],n,1)],-1).reshape(-1,3)
    I=np.arange(len(pr)*n).reshape(-1,n);A=np.hstack([I,I[:,:1]]);q=np.stack([A[:-1,:-1],A[1:,:-1],A[1:,1:],A[:-1,1:]],-1).reshape(-1,4)
    add(m,P.reshape(-1,3),N,np.vstack([q[:,:3],q[:,[0,2,3]]]),None,lm)
def cyl(a,b,r0,m,r1=None,n=10,lm=False,cap=True):
    a,b=np.array(a,float),np.array(b,float);r1=r0 if r1 is None else r1;d=b-a;L=np.linalg.norm(d);d/=L;u=np.cross(d,[0,0,1] if abs(d[2])<.9 else [1,0,0]);u/=np.linalg.norm(u);v=np.cross(d,u);t=np.linspace(0,2*np.pi,n,endpoint=False);ring=np.cos(t)[:,None]*u+np.sin(t)[:,None]*v
    ts=[0,.05,.2,.4,.6,.8,.95,1] if (not lm and L>.12) else [0,1]
    V=np.vstack([a+(b-a)*q+ring*(r0+(r1-r0)*q) for q in ts]);N=np.vstack([ring]*len(ts));F=[]
    for q in range(len(ts)-1):
        for i in range(n): j=(i+1)%n;o=q*n;F+=[(o+i,o+j,o+n+j),(o+i,o+n+j,o+n+i)]
    add(m,V,N,F,None,lm)
    if cap: add(m,np.vstack([b+ring*r1,[b]]),np.repeat(d[None],n+1,0),[(i,(i+1)%n,n) for i in range(n)],None,lm);add(m,np.vstack([a+ring*r0,[a]]),np.repeat(-d[None],n+1,0),[(i,(i+1)%n,n) for i in range(n)],None,lm)
def ball(c,r,m,n=10,lm=False,sc=(1,1,1)):
    th=np.linspace(0,np.pi,n);ph=np.linspace(0,2*np.pi,2*n,endpoint=False);D=np.stack([np.sin(th)[:,None]*np.cos(ph),np.sin(th)[:,None]*np.sin(ph),np.repeat(np.cos(th)[:,None],2*n,1)],-1);P=np.array(c)+D*r*np.array(sc)
    I=np.arange(n*2*n).reshape(n,-1);A=np.hstack([I,I[:,:1]]);q=np.stack([A[:-1,:-1],A[1:,:-1],A[1:,1:],A[:-1,1:]],-1).reshape(-1,4);add(m,P.reshape(-1,3),(D/np.array(sc)).reshape(-1,3),np.vstack([q[:,:3],q[:,[0,2,3]]]),None,lm)
def rbox(c,size,r,m,R=None,seg=5,lm=True,puff=0):
    # rounded box; puff bulges faces like a cushion
    c=np.array(c,float);h=np.array(size,float)/2;r=min(r,h.min()*.99);n=2*seg+1
    for ax in range(3):
        o=[k for k in range(3) if k!=ax]
        for sg in (-1,1):
            def line(H): 
                a=np.linspace(0,np.pi/4,seg); e=np.tan(a); return np.r_[-(H-r)-e[::-1]*r,np.linspace(-(H-r),H-r,7)[1:-1],(H-r)+e*r]
            u=line(h[o[0]]);v=line(h[o[1]]);U,W=np.meshgrid(u,v,indexing='ij');Q=np.zeros(U.shape+(3,));Q[...,o[0]]=U;Q[...,o[1]]=W;Q[...,ax]=sg*h[ax]
            C=np.clip(Q,-(h-r),h-r);D=Q-C;D/=np.linalg.norm(D,axis=-1,keepdims=True);P=C+D*r
            if puff: P[...,ax]+=sg*puff*np.cos(np.pi/2*np.clip(U/h[o[0]],-1,1))**.8*np.cos(np.pi/2*np.clip(W/h[o[1]],-1,1))**.8
            nn=D.copy()
            if puff: 
                g=np.gradient(P,axis=0);g2=np.gradient(P,axis=1);cn=np.cross(g,g2);cn/=np.linalg.norm(cn,axis=-1,keepdims=True)+1e-9;cn*=np.sign((cn*D).sum(-1,keepdims=True));nn=.5*cn+.5*D
            uvv=np.stack([U+c[o[0]],W+c[o[1]]],-1).reshape(-1,2);P=P.reshape(-1,3);nn=nn.reshape(-1,3)
            if R is not None:P=P@R.T;nn=nn@R.T
            I=np.arange(U.size).reshape(U.shape);q=np.stack([I[:-1,:-1],I[1:,:-1],I[1:,1:],I[:-1,1:]],-1).reshape(-1,4);add(m,P+c,nn,np.vstack([q[:,:3],q[:,[0,2,3]]]),uvv,lm)
def quad(p,m,n=None,uv=None,lm=True):
    p=np.array(p,float);nn=np.cross(p[1]-p[0],p[3]-p[0]) if n is None else np.array(n,float);add(m,p,np.repeat(nn[None],4,0),[(0,1,2),(0,2,3)],uv,lm)
def poly(p,z,m,up=1,uvrot=0,lm=True):
    from mathutils.geometry import tessellate_polygon
    from mathutils import Vector
    p=np.array(p,float)*K;F=tessellate_polygon([[Vector((x,y,0)) for x,y in p]]);c,s=np.cos(uvrot),np.sin(uvrot);U=np.stack([p[:,0]*c-p[:,1]*s,p[:,0]*s+p[:,1]*c],-1);add(m,np.c_[p,np.full(len(p),z)],np.tile([0,0,up],(len(p),1)),F,U,lm)
def prism(p,q,t,z0,z1,m,lm=True,d0=0,b=.002):
    # box along p->q in metres; thickness from d0 to t, on the right-hand side of p->q (x east, s south => inward/outward chosen by order)
    p,q=np.array(p,float),np.array(q,float);d=q-p;L=np.hypot(*d);a=np.arctan2(d[1],d[0]);R=rotz(a);box(p[0],p[1]+d0,z0,p[0]+L,p[1]+t,z1,m,b,lm=lm,R=R,c=(p[0],p[1],0))

def gridn(P,m,want,uv=None):
    # grid whose normals face `want` (a direction in authoring axes)
    P=np.asarray(P,float);n=np.cross(P[1:,:-1]-P[:-1,:-1],P[:-1,1:]-P[:-1,:-1]).reshape(-1,3).mean(0);grid(P,m,uv=uv,flip=float(n@np.array(want,float))<0)
def hroll(a,b,r,m,n=26,e=.028):
    # padded roll from a to b with softly rounded ends
    a,b=np.array(a,float),np.array(b,float);d=b-a;L=np.linalg.norm(d);d/=L;u=np.array([0,0,1.]);v=np.cross(d,u);t=np.linspace(0,np.pi/2,6)
    st=[(0,.0),(0,r*.5)]+[(e-e*np.cos(q),r-e+e*np.sin(q)) for q in t]+[(x,r) for x in np.linspace(e,L-e,max(3,int(L/.1)))[1:-1]]+[(L-e+e*np.sin(q),r-e+e*np.cos(q)) for q in t]+[(L,r*.5),(L,0.)]
    st=np.array(st);dr=np.gradient(st,axis=0);dr[0]=dr[1]=(0,1);dr[-1]=dr[-2]=(0,-1);an=np.linspace(0,2*np.pi,n,endpoint=False);ring=np.cos(an)[:,None]*u+np.sin(an)[:,None]*v
    V=(a+st[:,0,None,None]*d+st[:,1,None,None]*ring).reshape(-1,3);N=(dr[:,0,None,None]*ring-dr[:,1,None,None]*d).reshape(-1,3);I=np.arange(len(st)*n).reshape(-1,n);A=np.hstack([I,I[:,:1]]);q=np.stack([A[:-1,:-1],A[1:,:-1],A[1:,1:],A[:-1,1:]],-1).reshape(-1,4);add(m,V,N,np.vstack([q[:,:3],q[:,[0,2,3]]]))
def tufted(o,du,dv,nr,W,Hh,m,cell=(.17,.145),amp=.02):
    # buttoned panel: o corner, du/dv unit axes, nr outward
    o,du,dv,nr=[np.array(q,float) for q in (o,du,dv,nr)];nx=max(1,round(W/cell[0]));ny=max(1,round(Hh/cell[1]));a=np.linspace(0,1,int(W/.017)+1);b=np.linspace(0,1,int(Hh/.017)+1);A,B=np.meshgrid(a,b,indexing='ij');X=A*nx;Y=B*ny
    f=np.sqrt(np.abs(np.sin(np.pi*(X+Y)/1.)*np.sin(np.pi*(X-Y)/1.))+1e-4);f=np.minimum(1,f*1.25);ed=np.clip(np.minimum(np.minimum(A,1-A)*W,np.minimum(B,1-B)*Hh)/.035,0,1);h=amp*(f*ed**.5)
    P=o+A[...,None]*W*du+B[...,None]*Hh*dv+h[...,None]*nr;gridn(P,m,nr,uv=np.stack([A*W,B*Hh],-1))
    for i in range(2*nx+1):
        for j in range(1,2*ny):
            if (i+j)%2==0 and 0<i<2*nx: ball(o+du*W*i/(2*nx)+dv*Hh*j/(2*ny)+nr*.002,.0085,m,6)
