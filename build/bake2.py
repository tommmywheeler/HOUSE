exec(open('build.py').read())
import pickle;from scipy.ndimage import map_coordinates,gaussian_filter1d
from PIL import Image,ImageDraw
p=np.load('track.npy');dist=np.load('dist.npy');gx0,gz0,C=pickle.load(open('grid.pkl','rb'))
def closed(a,s): return gaussian_filter1d(a,s,axis=0,mode='wrap')
p=closed(p,2.2);q=np.vstack([p,p[:1]]);l=np.r_[0,np.cumsum(np.hypot(*np.diff(q,axis=0).T))];Ltot=l[-1];n=int(Ltot/.016)//5*5;t=np.linspace(0,Ltot,n,endpoint=False);p=np.stack([np.interp(t,l,q[:,i]) for i in (0,1)],1)
# start line on the long run past the fridge
i0=np.hypot(p[:,0]-1.35*K,p[:,1]+.72*K).argmin();p=np.roll(p,-i0,0);ds=Ltot/n
T=closed(np.roll(p,-1,0)-np.roll(p,1,0),3);T/=np.hypot(*T.T)[:,None];Nn=np.stack([-T[:,1],T[:,0]],1) # to the right of travel in x,s
cl=map_coordinates(dist,[(p[:,1]-gz0)/C-.5,(p[:,0]-gx0)/C-.5],order=1);d2=np.hypot(p[:,None,0]-p[None,:,0],p[:,None,1]-p[None,:,1]);ii=np.abs(np.arange(n)[:,None]-np.arange(n));ii=np.minimum(ii,n-ii);sep=np.where(ii*ds>.66,d2,9).min(1);hw=np.minimum(.235,np.minimum(cl-.022,sep/2-.014));hw=np.minimum(hw,np.minimum.reduce([np.roll(hw,k) for k in range(-12,13)]));hw=closed(hw,10)
rug=np.zeros(n)
for e0,s0,e1,s1 in ((-2.6,.75,-1.2,2.1),(-1.5,-1.0,-.92,.95)): rug=np.maximum(rug,((p[:,0]>e0*K-.16)&(p[:,0]<e1*K+.16)&(p[:,1]>s0*K-.16)&(p[:,1]<s1*K+.16))*.0145)
z=rug+.0009
print('len',Ltot,'dir',T[0],'width',hw.min()*2,hw.max()*2)
s_=np.arange(n+1)*ds
def strip(off,h,m,uv=None,sel=None,nrmup=True,flip=1):
    # off: list of lateral offsets (n,) ; h heights
    P=np.stack([np.stack([p[:,0]+Nn[:,0]*o,p[:,1]+Nn[:,1]*o,z+hh],-1) for o,hh in zip(off,h)],1);P=np.concatenate([P,P[:1]]);k=len(off);N=np.zeros_like(P)
    du=np.roll(P,-1,1)-P;du[:,-1]=du[:,-2];dn=np.concatenate([Nn,Nn[:1]])
    for j in range(k):
        a=P[:,min(j+1,k-1)]-P[:,max(j-1,0)];lat=(a[:,:2]*dn).sum(1);N[:,j]=np.c_[-dn*a[:,2:3],np.abs(lat)[:,None]+1e-6]*1.;N[:,j,:2]*=np.sign(lat)[:,None]
    I=np.arange((n+1)*k).reshape(n+1,k);rows=np.arange(n) if sel is None else np.where(sel)[0];qd=np.stack([I[rows][:,:-1],I[rows+1][:,:-1],I[rows+1][:,1:],I[rows][:,1:]],-1).reshape(-1,4)
    U=None
    if uv is not None: U=np.stack([np.repeat(s_[:,None]/.32*round(Ltot/.32)*.32/Ltot,k,1),np.repeat((np.arange(k)/(k-1))[None],n+1,0)],-1).reshape(-1,2)
    add(m,P.reshape(-1,3),N.reshape(-1,3),np.vstack([qd[:,:3],qd[:,[0,2,3]]]),U,False)
OUT.clear()
mat('kred','#c4161c',.28);mat('kwht','#efece4',.28);mat('tblk','#17181b',.3);mat('paint','#f3f0e6',.4)
for m in ('kred','kwht','tblk','paint'): BM[m]=bmat(m,MAT[m])
kw=.017;inn=[hw-kw]
k5=np.arange(n)%5<3
for sg in (-1,1): strip([sg*(hw-.0065),sg*hw,sg*(hw+.0065)],[0,0,0],'paint',sel=k5)
from geo import subdiv as geo_sub
def at(s,off): # s metres along from the line
    i=int(round(s/ds))%n;return p[i]+Nn[i]*off,T[i],z[i]
def fr(s,off): c,t_,zz=at(s,off);return c,np.arctan2(t_[1],t_[0]),zz
def lbox(s,o0,o1,l0,l1,h0,h1,m,b=.0003): # box in the local frame at distance s
    c,a,zz=fr(s,0);R=rotz(a);box(c[0]+l0,c[1]+o0,zz+h0,c[0]+l1,c[1]+o1,zz+h1,m,b,lm=False,R=R,c=(c[0],c[1],0))
w0=hw[0]-kw;nc=12
for i in range(nc):
    for j in range(3): lbox(0,-w0+2*w0*i/nc,-w0+2*w0*(i+1)/nc,-.024+j*.016,-.024+(j+1)*.016,0,.0006,'paint' if (i+j)%2 else 'tblk',0)
GR=[(-.125-.115*i,(-1 if i%2==0 else 1)*.078) for i in range(6)]
for s,o in GR:
    lbox(s,o-.034,o+.034,.070,.073,0,.0005,'paint',0)
    for q in (-.034,.031): lbox(s,o+q,o+q+.003,.045,.070,0,.0005,'paint',0)
# start gantry in bricks
G=hw[0]+.03
for sg in (-1,1):
    lbox(0,sg*G-.016,sg*G+.016,-.024,.024,-z[0],.012,'tblk',.0006)
    for j in range(9): lbox(0,sg*G-.008,sg*G+.008,-.008,.008,.012+j*.0192,.012+(j+1)*.0192-.0003,'kred' if j%2==0 else 'kwht',.0006)
top=.012+9*.0192;nb=22
for i in range(nb):
    for j in range(4): lbox(0,-G-.012+(2*G+.024)*i/nb,-G-.012+(2*G+.024)*(i+1)/nb,-.009,.009,top-.030+j*.0125,top-.030+(j+1)*.0125,'paint' if (i+j)%2 else 'tblk',.0003)
lbox(0,-G-.014,G+.014,-.012,.012,top+.020,top+.0245,'kred',.0005)
for i in range(int(2*G/.016)):
    c,t_,zz=at(0,-G+.008+i*.016);lathe(c[0],c[1],[(.0048,zz+top+.0245),(.0048,zz+top+.0275),(.0044,zz+top+.0282),(0,zz+top+.0282)],'kred',12)
keys=sorted(OUT);tr=mkobj('TR',keys)
# light probe just above the floor, for anything that moves
PX=np.arange(gx0,gx0+dist.shape[1]*C,.05);PZ=np.arange(gz0,gz0+dist.shape[0]*C,.05);X,Z=np.meshgrid(PX,PZ);I=np.arange(X.size).reshape(X.shape);qd=np.stack([I[:-1,:-1],I[1:,:-1],I[1:,1:],I[:-1,1:]],-1).reshape(-1,4)
me=bpy.data.meshes.new('pr');me.from_pydata(np.c_[X.ravel(),-Z.ravel(),np.full(X.size,.045)].tolist(),[],qd.tolist());me.materials.append(BM['paint']);pr=bpy.data.objects.new('pr',me);sc.collection.objects.link(pr)
print('probe up',me.polygons[0].normal[2],X.shape)
if me.polygons[0].normal[2]<0: me.flip_normals()
def vb(o,spp):
    m=o.data;ca=m.color_attributes.new(name='L',type='FLOAT_COLOR',domain='POINT');m.color_attributes.active_color=ca;bpy.ops.object.select_all(action='DESELECT');o.select_set(True);bpy.context.view_layer.objects.active=o;bk=sc.render.bake;bk.use_pass_color=False;bk.target='VERTEX_COLORS';sc.cycles.samples=spp;t=time.time();bpy.ops.object.bake(type='DIFFUSE',pass_filter={'DIRECT','INDIRECT'});q=np.zeros(len(m.vertices)*4,'f');ca.data.foreach_get('color',q);print('vb',time.time()-t,flush=True);return q.reshape(-1,4)[:,:3]
tr[0].hide_render=False;pr.hide_render=True;tl=vb(tr[0],96)
pr.hide_render=False;tr[0].hide_render=True;pl=vb(pr,64)
import cars;cars.carmats();CC=cars.all_cars();WH=cars.WH
# soft self-shadowing for each car, worked out under an even white sky
for o in list(sc.collection.objects): sc.collection.objects.unlink(o)
w_=wd.node_tree.nodes['Background'];w_.inputs[0].default_value=(1,1,1,1);w_.inputs[1].default_value=1
AO={}
for n_ in MAT:
    if n_ not in BM: BM[n_]=bmat(n_,MAT[n_])
_g=BM['p_glass'];_g.use_nodes=True;_nt=_g.node_tree;_nt.nodes.clear();_o=_nt.nodes.new('ShaderNodeOutputMaterial');_t=_nt.nodes.new('ShaderNodeBsdfTransparent');_nt.links.new(_t.outputs[0],_o.inputs[0])
for n_,d in CC.items():
    OUT.clear();ks=[]
    for m,l in d.items(): 
        q=[]
        for V,N,U_,F in l: V,N,U_,F=geo_sub(V,N,U_,F,.013);q.append((V,N,U_,F))
        d[m]=q;OUT[(m,False)]=q;ks.append((m,False))
    o=mkobj('c',ks);ex=[]
    for x_,s_2,r_c,w in WH[n_]:
        OUT.clear();OUT.update({(m,False):l for m,l in w.items()});ex.append(mkobj('w',list(OUT))[0])
    g=bpy.data.meshes.new('g');g.from_pydata([(-1,-1,0),(1,-1,0),(1,1,0),(-1,1,0)],[],[(0,1,2,3)]);g.materials.append(BM['tblk']);go=bpy.data.objects.new('g',g);sc.collection.objects.link(go)
    a=vb(o[0],48).mean(1);a=np.clip(a,0,1.2);k=0
    from scipy.spatial import cKDTree
    q=np.c_[o[1],o[2]*.02];dd,ii=cKDTree(q).query(q,k=8);a=(a[ii]*np.exp(-(dd/.006)**2)).sum(1)/np.exp(-(dd/.006)**2).sum(1)
    AO[n_]={}
    for m,_ in ks: c=sum(len(x[0]) for x in d[m]);AO[n_][m]=a[k:k+c];k+=c
    for x in [o[0],go]+ex: sc.collection.objects.unlink(x)
pose=[(*fr(s,o)[0],fr(s,o)[1],fr(s,o)[2]) for s,o in GR]
pickle.dump(dict(tr=tr[1:],tl=tl,pl=pl.reshape(*X.shape,3),pg=(gx0,gz0,.05),mat=MAT,cars=CC,wh=WH,ao=AO,pose=pose,track=np.c_[p,hw,z][::3],L=Ltot),open('race.pkl','wb'));print('DONE',[len(x) for x in OUT.values()][:3])
