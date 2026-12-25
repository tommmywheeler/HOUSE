import pickle,numpy as np,heapq
from PIL import Image,ImageDraw
from scipy.ndimage import distance_transform_edt,map_coordinates,gaussian_filter1d
from matplotlib.path import Path
D=pickle.load(open('geo.pkl','rb'));K=1.04;C=.02
allV=D['geo']['LM'][0];lo=allV.min(0);hi=allV.max(0);x0,z0=lo[0]-.2,lo[2]-.2;W,H=int((hi[0]-lo[0]+.4)/C),int((hi[2]-lo[2]+.4)/C)
exec(open('scene.py').read().split('CE=lambda')[0].split('# ---------- shell ----------')[1].split("poly(LR")[0])
gx,gy=np.meshgrid(x0+(np.arange(W)+.5)*C,z0+(np.arange(H)+.5)*C);pp=np.c_[gx.ravel(),gy.ravel()];ins=np.zeros(W*H,bool)
for q in (LR,HL,KD,[(-.02,-1.02),(.15,-1.02),(.15,.57),(-.02,.57)],[(.9,-1.07),(1.15,-1.07),(1.15,.57),(.9,.57)]): ins|=Path(np.array(q)*K).contains_points(pp)
ob=~ins.reshape(H,W);a,b=.02,.066
for k in ('LM','VC'):
    V,N,U,F,MI,sl=D['geo'][k];tri=V[F];ok=(tri[...,1].max(1)>a)&(tri[...,1].min(1)<b)&(np.array([s!='needle' for s in sl])[MI]);tri=tri[ok];L=np.max([np.linalg.norm(tri[:,i]-tri[:,(i+1)%3],axis=1) for i in range(3)],0);n=np.clip((L/.012).astype(int)+1,1,700)
    for n_ in np.unique(n):
        t=tri[n==n_];i,j=np.meshgrid(np.arange(n_+1),np.arange(n_+1));s=i+j<=n_;w1,w2=i[s]/n_,j[s]/n_;st=max(1,2000000//len(w1))
        for c in range(0,len(t),st):
            q=t[c:c+st];P=(q[:,None,0]*(1-w1-w2)[None,:,None]+q[:,None,1]*w1[None,:,None]+q[:,None,2]*w2[None,:,None]).reshape(-1,3);P=P[(P[:,1]>a)&(P[:,1]<b)];X=((P[:,0]-x0)/C).astype(int);Z=((P[:,2]-z0)/C).astype(int);o=(X>=0)&(X<W)&(Z>=0)&(Z<H);ob[Z[o],X[o]]=True
dist=distance_transform_edt(~ob)*C;gyD,gxD=np.gradient(dist,C)
at=lambda A,p:map_coordinates(A,[(p[:,1]-z0)/C-.5,(p[:,0]-x0)/C-.5],order=1,mode='nearest')
cell=lambda p:(int((p[1]*K-z0)/C),int((p[0]*K-x0)/C))
def astar(s,g,blk):
    cl=np.minimum(dist,blk);ok=cl>.11;cost=1+7*np.clip((.30-cl)/.18,0,1)**2
    def near(c):
        if ok[c]: return c
        Y,X=np.where(ok);i=((Y-c[0])**2+(X-c[1])**2).argmin();return (Y[i],X[i])
    s,g=near(s),near(g);Q=[(0,s)];G={s:0};P={}
    while Q:
        f,c=heapq.heappop(Q)
        if c==g: break
        for dy,dx in ((0,1),(1,0),(0,-1),(-1,0),(1,1),(1,-1),(-1,1),(-1,-1),(1,2),(2,1),(-1,2),(2,-1),(1,-2),(-2,1),(-1,-2),(-2,-1)):
            n=(c[0]+dy,c[1]+dx)
            if not(0<=n[0]<H and 0<=n[1]<W) or not ok[n]: continue
            q=G[c]+np.hypot(dy,dx)*cost[n]
            if q<G.get(n,1e9): G[n]=q;P[n]=c;heapq.heappush(Q,(q+np.hypot(n[0]-g[0],n[1]-g[1]),n))
    if g not in P: return None
    o=[g]
    while o[-1]!=s: o.append(P[o[-1]])
    return o[::-1]
def resample(p,ds):
    q=np.vstack([p,p[:1]]);l=np.r_[0,np.cumsum(np.hypot(*np.diff(q,axis=0).T))];n=int(l[-1]/ds);t=np.linspace(0,l[-1],n,endpoint=False);return np.stack([np.interp(t,l,q[:,i]) for i in (0,1)],1),l[-1]
def gen(seed):
    r=np.random.default_rng(seed);j=lambda e,s,d=.12:(e+r.uniform(-d,d),s+r.uniform(-d,d));ch=lambda *o:o[r.integers(len(o))]
    w=[j(.45,-.72,.05),j(-1.0,-1.2,.08),j(-1.9,-1.42,.04),j(-2.75,-1.42,.04),j(-3.0,-.8,.03),j(-3.0,.3,.03),j(-2.95,1.07,.02),j(-2.98,1.8,.03),j(-3.0,2.8,.04),j(-2.98,3.55,.04),*ch([j(-2.3,3.75,.04)],[j(-2.35,3.9,.03)]),j(-1.76,4.1,.05),j(-1.76,4.62,.04),j(-.98,4.78,.04),j(-.68,4.2,.05),j(-.72,3.1,.08),j(-.80,2.3,.04),j(-.72,1.5,.04),j(-.70,.75,.04),j(-.45,.22,.04),j(-.05,.20,.03),
       j(.36,.9,.0),j(.36,2.8,.0),j(.42,4.35,.03),j(.95,4.5,.06),j(.72,3.9,.02),j(.70,2.8,.0),j(.70,1.2,.0),j(.85,.28,.03),
       j(1.70,.75,.03),(1.83,1.45),(1.835,2.3),(1.835,3.3),(1.84,3.95),j(2.38,4.3,.03),j(2.78,4.72,.03),j(3.02,5.2,.02),(3.45,5.36),j(3.93,5.18,.02),j(4.15,4.5,.03),j(4.35,3.9,.03),(4.72,3.4),(4.72,2.6),j(4.3,2.25,.03),j(3.55,2.42,.06),(2.98,2.27),(2.62,2.24),j(2.33,1.75,.03),j(2.72,1.05,.05),
       j(3.1,.3,.08),j(4.15,.2,.1),j(4.2,-1.0,.08),j(4.15,-2.6,.08),j(3.6,-2.65,.05),j(3.55,-1.5,.06),j(2.9,-.75,.08),j(1.7,-.7,.08)]
    full=[];blk=np.full((H,W),9.)
    for a_,b_ in zip(w,w[1:]+w[:1]):
        s=astar(cell(a_),cell(b_),blk)
        if s is None: return None
        full+=s[:-1]
        old=full[:-28] if len(full)>28 else []
        if old: m=np.ones((H,W),bool);o=np.array(old);m[o[:,0],o[:,1]]=False;blk=distance_transform_edt(m)*C-.16
        if b_ is w[0]: pass
        if len(full)>28:
            st=np.array(full[:30]);
            if b_ is w[-1]: blk=np.full((H,W),9.);o=np.array(full[60:-28]);m=np.ones((H,W),bool);m[o[:,0],o[:,1]]=False;blk=distance_transform_edt(m)*C-.16
    p=np.array(full,float)[:,::-1]*C+C/2+[x0,z0];p,L=resample(p,.03)
    for it in range(280):
        n=len(p);l=(np.roll(p,1,0)+np.roll(p,-1,0))/2-p;l2=(np.roll(l,1,0)+np.roll(l,-1,0))/2-l;lw=(np.roll(p,6,0)+np.roll(p,-6,0))/2-p;lw=lw-(np.roll(lw,6,0)+np.roll(lw,-6,0))/2*.55;v=.30*l-.20*l2+.06*lw
        c=at(dist,p);g=np.stack([at(gxD,p),at(gyD,p)],1);v+=g*np.clip(.250-c,0,.07)[:,None]*.26
        if it%3==0 or len(rep)!=n:
            d=p[:,None]-p[None];r2=np.hypot(d[...,0],d[...,1]);ii=np.abs(np.arange(n)[:,None]-np.arange(n));ii=np.minimum(ii,n-ii);m=(ii>22)&(r2<.50);rep=(d/np.maximum(r2,1e-3)[...,None]*np.clip(.50-r2,0,.06)[...,None]*m[...,None]).sum(1)/np.maximum(m.sum(1),1)[:,None]*.5
        p=p+v+rep*.6
        if it%40==39:p,L=resample(p,.03)
    n=len(p);t=np.roll(p,-1,0)-np.roll(p,1,0);h=np.unwrap(np.arctan2(t[:,1],t[:,0]));k=np.abs(np.angle(np.exp(1j*(np.roll(h,-2)-np.roll(h,2)))))/(4*.03);c=at(dist,p);d=p[:,None]-p[None];r2=np.hypot(d[...,0],d[...,1]);ii=np.abs(np.arange(n)[:,None]-np.arange(n));ii=np.minimum(ii,n-ii);sep=np.where(ii>22,r2,9).min(1)
    turn=np.abs(np.diff(h)).sum();global LASTW;LASTW=np.minimum(.235,np.minimum(c-.022,sep/2-.012));print('  half width min %.3f median %.3f'%(LASTW.min(),np.median(LASTW)),np.round(np.percentile(LASTW,[5,10,25,75]),3));return p,L,c.min(),sep.min(),1/k.max(),turn
if __name__=='__main__':
    res=[]
    for s in (6,2,1):
        g=gen(s)
        if g: res.append((s,g));print(s,'L %.1f clear %.3f sep %.3f minR %.3f turn %.1f'%g[1:],flush=True)
        else: print(s,'none')
    def score(g): return min(g[2],.21)*30+min(g[3],.40)*14+min(g[4],.2)*12+g[1]*.12
    res.sort(key=lambda x:-score(x[1]));best=res[0];print('best',best[0]);p=best[1][0];np.save('track.npy',p);np.save('dist.npy',dist);pickle.dump((x0,z0,C),open('grid.pkl','wb'))
    ims=[]
    for s,g in res[:3]:
        im=Image.fromarray((~ob*200+40).astype('uint8')).convert('RGB').resize((W*2,H*2));d=ImageDraw.Draw(im);q=[((x-x0)/C*2,(z-z0)/C*2) for x,z in g[0]];d.line(q+q[:1],fill=(220,40,40),width=38);d.line(q+q[:1],fill=(60,60,70),width=32);ims.append(im)
    o=Image.new('RGB',(W*6,H*2))
    for i,im in enumerate(ims):o.paste(im,(i*W*2,0))
    o.save('trk.png')
