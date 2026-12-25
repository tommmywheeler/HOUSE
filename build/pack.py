import pickle,numpy as np,json,sys,gzip,base64,ctypes
from PIL import Image
from scipy.ndimage import binary_dilation,distance_transform_edt
pre=sys.argv[1] if len(sys.argv)>1 else ''
D=pickle.load(open(pre+'baked.pkl','rb'));S=D['S'];MAT=D['mat'];RNG=6.;RC=pickle.load(open('race.pkl','rb'));MAT={**RC['mat'],**MAT};D['geo']['TR']=RC['tr']
def den(a):
    a=np.ascontiguousarray(a.astype('f'));o=np.zeros_like(a);d=oidn.NewDevice();oidn.CommitDevice(d);f=oidn.NewFilter(d,'RTLightmap');
    oidn.SetSharedFilterImage(f,'color',a,oidn.FORMAT_FLOAT3,a.shape[1],a.shape[0]);oidn.SetSharedFilterImage(f,'output',o,oidn.FORMAT_FLOAT3,a.shape[1],a.shape[0]);oidn.CommitFilter(f);oidn.ExecuteFilter(f);print('oidn',oidn.GetDeviceError(d));return o
from scipy.spatial import cKDTree
def smooth(V,N,L):
    q=np.c_[V,N*.35];t=cKDTree(q);k=48;n=len(V);lum=L.sum(1)
    D_=np.empty((n,k),'f4');I=np.empty((n,k),'i4')
    for a in range(0,n,40000): d,i=t.query(q[a:a+40000],k=k,workers=2);D_[a:a+40000]=d;I[a:a+40000]=i
    sg=np.clip(1.5*D_[:,10],.035,.26)
    def geo(a,b):
        i=I[a:b];pl=((V[i]-V[a:b,None])*N[a:b,None]).sum(-1);nd=np.clip((N[i]*N[a:b,None]).sum(-1),0,1)
        return np.exp(-(D_[a:b]/sg[a:b,None])**2)*nd**4*np.exp(-(pl/.05)**2)+1e-9
    # points tucked inside a neighbouring part read far too dark: lift them to what surrounds them
    for it in range(2):
        out=L.copy();l=L.sum(1)
        for a in range(0,n,40000):
            b=min(n,a+40000);w=geo(a,b);i=I[a:b];li=l[i];o=np.argsort(li,1);cw=np.cumsum(np.take_along_axis(w,o,1),1);m=(cw>=cw[:,-1:]*.62).argmax(1);hi=np.take_along_axis(li,o,1)[np.arange(b-a),m];bad=l[a:b]<.55*hi
            g=w*(li>.55*hi[:,None])*(li<2.2*hi[:,None]+1e-6)+1e-12;out[a:b][bad]=((L[i]*g[...,None]).sum(1)/g.sum(1)[:,None])[bad]
        L=out
    for it in range(4):
        out=np.empty_like(L);l=L.sum(1)
        for a in range(0,n,40000):
            b=min(n,a+40000);i=I[a:b];w=geo(a,b)*np.exp(-np.abs(l[i]-l[a:b,None])/(.8*l[a:b,None]+.05));out[a:b]=(L[i]*w[...,None]).sum(1)/w.sum(1)[:,None]
        L=out
    return L
g_=D['geo']['VC'];D['vc']=smooth(g_[0],g_[1],D['vc'].astype('f4'))
V_,N_,_,F_,MI_,sl_=g_;tv=np.unique(F_[MI_==sl_.index('trim')]);tv=tv[(V_[tv,1]<.142)&(np.abs(N_[tv,1])<.75)&~((np.abs(V_[tv,0]-.93*1.04)<.006)&(V_[tv,2]>.55)&(V_[tv,2]<4.2))]
px,pz,pc_=RC['pg'];PL_=RC['pl'];q=V_[tv]+N_[tv]*.085;ii=np.clip(((q[:,0]-px)/pc_).round().astype(int),0,PL_.shape[1]-1);jj=np.clip(((q[:,2]-pz)/pc_).round().astype(int),0,PL_.shape[0]-1);new=PL_[jj,ii]*(.80+.9*V_[tv,1:2]);up=np.maximum(new,D['vc'][tv]*.6)
tt=cKDTree(np.c_[V_[tv],N_[tv]*.3]);dq,iq=tt.query(np.c_[V_[tv],N_[tv]*.3],k=min(20,len(tv)));w_=np.exp(-(dq/.25)**2);D['vc'][tv]=(up[iq]*w_[...,None]).sum(1)/w_.sum(1)[:,None]
Vn,nl=D['np'];d_,i_=cKDTree(Vn).query(D['geo']['ND'][0],k=9);D['nd']=nl[i_].mean(1)
for k in ('envk','envl'):
    e=np.roll(np.load(k+'.npy'),-256,1);Image.fromarray((np.sqrt(np.clip(e,0,16)/16)*255+.5).astype('uint8')).save(f'site/{k}.jpg',quality=92,subsampling=0)
blob=[];off=0;prims=[]
def put(a):
    global off
    b=a.tobytes();b+=b'\0'*(-len(b)%4);blob.append(b);o=off;off+=len(b);return o
allV=np.vstack([D['geo'][k][0] for k in D['geo']]);lo=allV.min(0);hi=allV.max(0);sc=(hi-lo)
def cellof(V,F):
    c=V[F].mean(1);x,z=c[:,0],c[:,2];return np.where(x<.068,np.where(z<1.0,0,1),np.where(x<1.63,np.where(z<.6,2,3),np.where(z<.7,4,5)))
for g,(V,N,U,F,MI,slots) in D['geo'].items():
  CE_=cellof(V,F)
  for i,m in enumerate(slots):
    for ce in range(6):
        sel=(MI==i)&(CE_==ce);f=F[sel]
        if not len(f): continue
        if g=='LM':
            c=np.repeat(np.where(sel)[0],3)*3+np.tile([0,1,2],len(f));lu=np.round(np.clip(D['u'][c],0,1)*65535).astype('u2');key=np.c_[f.ravel(),lu.astype(int)];un,inv=np.unique(key,axis=0,return_inverse=True);vi=un[:,0];ind=inv.ravel()
        else: vi,ind=np.unique(f.ravel(),return_inverse=True);ind=ind.ravel()
        uv=U[vi];uv=uv-np.floor(uv.min(0)) if MAT[m]['tex'] not in ('art','map') else uv;us=float(np.abs(uv).max()) or 1.
        p=dict(m=m,g=g,ce=ce,n=len(vi),i=len(ind),us=us,p=put(np.c_[np.round((V[vi]-lo)/sc*65535),np.zeros(len(vi))].astype('u2')),nr=put(np.c_[np.round(N[vi]*127),np.zeros(len(vi))].astype('i1')),uv=put(np.round(uv/us*32767).astype('i2')))
        if g=='LM':p['l']=put(un[:,1:].astype('u2'))
        if g=='VC':p['c']=put(np.c_[np.round(np.sqrt(np.clip(D['vc'][vi],0,RNG)/RNG)*255),np.full(len(vi),255)].astype('u1'))
        if g=='ND':p['g']='VC';p['c']=put(np.c_[np.round(np.sqrt(np.clip(D['nd'][vi],0,RNG)/RNG)*255),np.full(len(vi),255)].astype('u1'))
        if g=='TR':p['g']='VC';p['c']=put(np.c_[np.round(np.sqrt(np.clip(RC['tl'][vi],0,RNG)/RNG)*255),np.full(len(vi),255)].astype('u1'))
        p['w']=len(vi)>65535;p['ix']=put(ind.astype('u4' if p['w'] else 'u2'));prims.append(p)
for ci,(cn_,d) in enumerate(RC['cars'].items()):
    lc,sz=np.array([-.12,-.02,-.06]),np.array([.24,.10,.12])
    parts=[(m,l,None) for m,l in d.items()]+[(m,l,(x,s,r)) for x,s,r,w in RC['wh'][cn_] for m,l in w.items()]
    for m,l,wh in parts:
        k0=0;V=[];N=[];F=[]
        for v,n,u,f in l: V.append(v);N.append(n);F.append(f+k0);k0+=len(v)
        V,N,F=map(np.vstack,(V,N,F));V=V-np.array([wh[0],wh[2],wh[1]]) if wh else V;vi,ind=np.unique(F.ravel(),return_inverse=True);ind=ind.ravel()
        ao=RC['ao'][cn_][m] if wh is None else np.ones(len(V));prims.append(dict(m=m,g='CAR',car=ci,c=put(np.c_[np.round(np.sqrt(np.clip(np.repeat(ao[vi][:,None],3,1),0,1))*255),np.full(len(vi),255)].astype('u1')),**({'wh':[float(q) for q in wh]} if wh else {}),n=len(vi),i=len(ind),us=1.,p=put(np.c_[np.round((V[vi]-lc)/sz*65535),np.zeros(len(vi))].astype('u2')),nr=put(np.c_[np.round(N[vi]*127),np.zeros(len(vi))].astype('i1')),w=len(vi)>65535,ix=put(ind.astype('u4' if len(vi)>65535 else 'u2'))))
from scipy.ndimage import gaussian_filter
dd=np.load('dist.npy');sx0,sz0,sC=pickle.load(open('grid.pkl','rb'));Image.fromarray(np.round(np.clip(gaussian_filter(dd,.6),0,.5)*510).astype('uint8')).save('site/sdf.png')
Image.fromarray(np.round(np.sqrt(np.clip(RC['pl'],0,RNG)/RNG)*255).astype('uint8')).save('site/probe.png')
# occupancy grids: what blocks a walking person, and a toy car
C=.02;x0,z0=lo[0]-.2,lo[2]-.2;W,Hh=int((sc[0]+.4)/C),int((sc[2]+.4)/C);from matplotlib.path import Path
exec(open('scene.py').read().split('CE=lambda')[0].split('# ---------- shell ----------')[1].split("poly(LR")[0])
K=1.04;gx,gy=np.meshgrid(x0+(np.arange(W)+.5)*C,z0+(np.arange(Hh)+.5)*C);pp=np.c_[gx.ravel(),gy.ravel()];ins=np.zeros(W*Hh,bool)
for q in (LR,HL,KD,CO,[(-.02,-1.02),(.15,-1.02),(.15,.57),(-.02,.57)],[(.9,-1.07),(1.15,-1.07),(1.15,.57),(.9,.57)]): ins|=Path(np.array(q)*K).contains_points(pp)
ins=ins.reshape(Hh,W)
r=np.random.default_rng(1);occ={}
for nm,a,b,rad in (('walk',.2,1.5,.17),):
    g_=~ins
    for k in ('LM','VC'):
        V,N,U,F,MI,sl=D['geo'][k];tri=V[F];ok=(tri[...,1].max(1)>a)&(tri[...,1].min(1)<b)&(np.array([s!='needle' for s in sl])[MI]);tri=tri[ok]
        L=np.max([np.linalg.norm(tri[:,i]-tri[:,(i+1)%3],axis=1) for i in range(3)],0);n=np.clip((L/.012).astype(int)+1,1,700)
        for n_ in np.unique(n):
            t=tri[n==n_];i,j=np.meshgrid(np.arange(n_+1),np.arange(n_+1));s=i+j<=n_;w1,w2=i[s]/n_,j[s]/n_
            for c in range(0,len(t),max(1,2000000//len(w1))):
                q=t[c:c+max(1,2000000//len(w1))];P=q[:,None,0]*(1-w1-w2)[None,:,None]+q[:,None,1]*w1[None,:,None]+q[:,None,2]*w2[None,:,None];P=P.reshape(-1,3);P=P[(P[:,1]>a)&(P[:,1]<b)];X=((P[:,0]-x0)/C).astype(int);Z=((P[:,2]-z0)/C).astype(int);o=(X>=0)&(X<W)&(Z>=0)&(Z<Hh);g_[Z[o],X[o]]=True
    d=distance_transform_edt(~g_)*C<rad;occ[nm]=base64.b64encode(np.packbits(d).tobytes()).decode();print(nm,'free m2',(~d).sum()*C*C);Image.fromarray((~d*255).astype('uint8')).save(f'occ_{nm}.png')
# glow points: centre of every small light
gl=[]
V,N,U,F,MI,sl=D['geo']['EM']
from scipy.sparse import coo_matrix;from scipy.sparse.csgraph import connected_components
E=np.vstack([F[:,:2],F[:,1:]]);_,lab=connected_components(coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),)*2),False)
mv=np.zeros(len(V),int);mv[F.ravel()]=np.repeat(MI,3);cn=np.bincount(lab);ce=np.stack([np.bincount(lab,V[:,i]) for i in range(3)],1)/cn[:,None];fm=np.zeros(len(cn),int);fm[lab]=mv
for c,m in zip(ce,fm):
    if sl[m] in ('bulb','fairy','fairyr'): gl.append([*[round(float(v),3) for v in c],['bulb','fairy','fairyr'].index(sl[m])])
MAT['steel']=dict(MAT['steel'],col='#c2c4c6',rough=.36,metal=.92,nrm=None,tex=None);MAT['chrome']=dict(MAT['chrome'],rough=.16)
used={p['m'] for p in prims};MAT={k:v for k,v in MAT.items() if k in used}
ph,pw=RC['pl'].shape[:2]
hd=dict(race=dict(pose=[[float(x) for x in q] for q in RC['pose']],names=list(RC['cars']),track=np.round(RC['track'],4).tolist(),length=RC['L'],sdf=[float(sx0),float(sz0),sC,dd.shape[1],dd.shape[0]],car=dict(lo=[-.12,-.02,-.06],sc=[.24,.10,.12]),probe=[float(RC['pg'][0])-.025,float(RC['pg'][1])-.025,pw*.05,ph*.05]),lo=lo.tolist(),sc=sc.tolist(),prims=prims,mat=MAT,rng=RNG,occ=dict(x0=float(x0),z0=float(z0),c=C,w=W,h=Hh,**occ),glow=gl)
h=json.dumps(hd,default=float).encode();h+=b' '*(-len(h)%4);raw=np.array([len(h)],'u4').tobytes()+h+b''.join(blob);z=gzip.compress(raw,9);open('house.bin','wb').write(z);print('raw',len(raw)/1e6,'gz',len(z)/1e6,'prims',len(prims),'glow',len(gl))
