from geo import *
import numpy as np
r=np.random.default_rng(11)
H=2.42
mat('wall','#efe7da',.92,nrm=None); mat('ceil','#f4f0e8',.95); mat('cap','#1c1d30',.9); mat('trim','#f3efe6',.45); mat('door','#f4f3ee',.35)
mat('herr','#ffffff',.42,tex='herr',nrm='herr_n',uv=2.4,ns=.6); mat('oakf','#ffffff',.45,tex='oak',nrm='oak_n',uv=3.2,ns=.7); mat('carpet','#3a302c',.98,nrm='fab_n',uv=.3)
mat('map','#ffffff',.7,tex='map'); mat('art','#ffffff',.6,tex='art'); mat('frameb','#17171a',.35); mat('framew','#efece5',.5)
mat('cab','#a9aa9c',.5); mat('cabin','#8d8e81',.7); mat('quartz','#ffffff',.18,tex='quartz',uv=1.2); mat('steel','#b9b6b0',.28,1); mat('chrome','#d8d6d2',.12,1); mat('black','#141416',.4); mat('gloss','#08080a',.08); mat('iron','#26231f',.55,.6)
mat('glass','#070b14',.05); mat('shut','#b9b4a8',.55); mat('blind','#ebe7de',.5); mat('rad','#ece6d8',.4)
mat('oak','#b98650',.5,tex='grain',uv=.9); mat('pine','#d79a55',.45,tex='grain',uv=.9); mat('dark','#4a382c',.5,tex='grain',uv=.9); mat('cream','#e6d9c8',.6); mat('sage','#a6a997',.55)
mat('sofa','#7a6a5d',.85,nrm='fab_n',uv=.35,ns=.5); mat('sofad','#66584d',.88,nrm='fab_n',uv=.35,ns=.5); mat('fur','#86705a',1,tex='fur',nrm='fur_n',uv=.55,ns=1.3); mat('green','#2f463f',.8,nrm='fab_n',uv=.35,ns=.5); mat('navy','#1d3a54',.8,nrm='fab_n',uv=.35,ns=.5)
mat('teal','#16505e',.7,nrm='fab_n',uv=.35,ns=.4); mat('tealq','#16505e',.7,nrm='quilt_n',uv=.32,ns=.8); mat('red','#c3141a',.95,nrm='fab_n',uv=.25); mat('white','#f1ece4',.97,nrm='fur_n',uv=.4,ns=.7)
mat('cloth','#ffffff',.38,tex='stars',uv=.75); mat('jute','#ffffff',.95,tex='jute',nrm='jute_n',uv=.7); mat('rib','#8d8577',.95,nrm='jute_n',uv=.5); mat('curt','#a89d8f',.9,nrm='fab_n',uv=.25,ns=.5)
mat('pc1','#8c2f28',.9,nrm='fab_n',uv=.3); mat('pc2','#c08a4a',.9,nrm='fab_n',uv=.3); mat('pc3','#b9ab98',.9,nrm='fab_n',uv=.3); mat('pc4','#24474a',.9,nrm='fab_n',uv=.3)
mat('gold','#b08d4c',.35,1); mat('blue','#9db3ad',.6); mat('terra','#e9e4da',.6); mat('leaf','#3c5b2c',.7,side=1); mat('needle','#3a5a34',.85,side=1); mat('bark','#4a3626',.9)
mat('bulb','#ffdca0',.5,emit=14,kind='emit'); mat('fairy','#fff0c4',.5,emit=9,kind='emit'); mat('fairyr','#ff2a55',.5,emit=7,kind='emit'); mat('tv','#ffffff',.3,tex='art',emit=1.5,kind='emit'); mat('ring','#ff4a20',.3,emit=4,kind='emit'); mat('shade','#ffe2a8',.8,emit=2.6,kind='emit'); mat('cglass','#ffffff',.05,kind='glass')
mat('gift1','#b8161c',.45); mat('gift2','#e9e2d6',.5); mat('bau1','#b98d3e',.3,1); mat('bau2','#8e1420',.25,.6); mat('bau3','#b9a78c',.6)

# ---------- shell ----------
LR=[(-3.5,-1.85),(0,-1.85),(0,-1.0),(0.0,.55),(0,5.05),(-.85,5.05),(-1.3,5.6),(-2.5,5.6),(-2.95,5.05),(-3.5,5.05)]
HL=[(0,-1.0),(.95,-1.0),(1.1,-1.0),(1.1,.55),(.93,.55),(.93,3.95),(1.53,3.95),(1.53,5.05),(.13,5.05),(.13,.55),(0,.55)]
KD=[(1.1,-1.85),(2.58,-1.85),(2.58,-3.65),(5.1,-3.65),(5.1,5.05),(4.4,5.05),(3.95,5.6),(2.95,5.6),(2.5,5.05),(1.6,5.05),(1.6,.55),(1.1,.55)]
CO=[(.13,-3.0),(.95,-3.0),(.95,-1.0),(.13,-1.0)]
poly(LR,0,'oakf'); poly(HL,0,'herr',uvrot=np.pi/4); poly(KD,0,'herr',uvrot=np.pi/4); poly(CO,0,'carpet')
CE=lambda p:poly(p,H,'ceil',-1)
CE(LR);CE(KD);CE(CO);CE([(0,-1.0),(1.1,-1.0),(1.1,.55),(.13,.55),(0,.55)]);CE([(.13,.55),(.93,.55),(.93,5.05),(.13,5.05)]);CE([(.93,3.0),(1.53,3.0),(1.53,5.05),(.93,5.05)])
poly([(.93,.55),(1.53,.55),(1.53,3.0),(.93,3.0)],H+.012,'cap',-1)
def W(e0,s0,e1,s1,z0=0,z1=H,skip='',m='wall',cap=True):
    B(e0,s0,z0,e1,s1,z1,m,0,skip=skip+'BT' if z0==0 else skip+'T')
    if cap and z1>=H: B(e0,s0,H,e1,s1,H+.01,'cap',0,skip='B',lm=False)
def WW(e0,s0,e1,s1,a0,a1,z0,z1,skip): # wall with one opening along its long axis
    if e1-e0>s1-s0:
        W(e0,s0,a0,s1,skip=skip);W(a1,s0,e1,s1,skip=skip)
        W(a0,s0,a1,s1,z1,H,skip)
        if z0>0:W(a0,s0,a1,s1,0,z0,skip.replace('T',''));B(a0,s0,z0-.002,a1,s1,z0,'trim',0)
    else:
        W(e0,s0,e1,a0,skip=skip);W(e0,a1,e1,s1,skip=skip);W(e0,a0,e1,a1,z1,H,skip)
        if z0>0:W(e0,a0,e1,a1,0,z0,skip);B(e0,a0,z0-.002,e1,a1,z0,'trim',0)
WW(-3.68,-1.85,-3.5,5.05,-1.05,.1,.95,2.1,'W')
WW(-3.68,-2.03,0.0,-1.85,-2.8,-1.05,0,2.1,'N')
W(0,.55,.13,5.05); W(0,-1.85,.13,-1.0); W(0,-1.0,.13,.55,2.16,H)
W(0,-3.1,.13,-1.85,skip='W'); W(.13,-3.1,1.1,-3.0,skip='N'); W(.95,-3.0,1.1,-1.05); W(.13,-1.95,.95,-1.8,2.05,H)
W(1.1,-2.0,2.46,-1.85,skip='N'); W(2.4,-3.83,2.58,-1.85,skip='W'); WW(2.58,-3.83,5.28,-3.65,3.3,4.75,1.05,1.98,'N')
W(5.1,-3.65,5.28,5.05,skip='E'); W(.95,-1.05,1.1,.55,2.18,H)
W(1.53,.55,1.6,5.05); W(.93,.55,1.53,.62)
for a,b in ((-3.68,-2.95),(-.85,0),(1.14,1.6),(1.6,2.5),(4.4,5.28)): W(a,5.05,b,5.23,skip='S')
W(0,5.05,.3,5.23,skip='S')
# beams
for e0,s0,e1,s1,z in ((-3.5,.8,0,1.1,2.18),(1.6,.42,5.1,.68,2.16),(2.58,-2.0,5.1,-1.75,2.12)): B(e0,s0,z,e1,s1,H,'wall',0,skip='T')
B(-3.5,.82,0,-3.28,1.08,2.18,'wall',0,skip='BTW'); B(-.2,.55,0,0,.85,H,'wall',0,skip='BTE')
# skirting
def skirt(e0,s0,e1,s1,nx,ns):
    t=.018/K;e,f=sorted((e0,e1)),sorted((s0,s1)); a=[e[0]+min(0,nx*t),f[0]+min(0,ns*t),e[1]+max(0,nx*t),f[1]+max(0,ns*t)]; B(a[0],a[1],0,a[2],a[3],.13,'trim',.005)
for q in ((-3.5,-1.85,-3.5,.82,1,0),(-3.5,1.08,-3.5,5.05,1,0),(-3.5,-1.85,-2.8,-1.85,0,1),(-1.05,-1.85,0,-1.85,0,1),(0,-1.85,0,-1,-1,0),(0,.85,0,5.05,-1,0),(-.2,.55,-.2,.85,-1,0),(-.2,.55,.13,.55,0,-1),(.13,.55,.13,5.05,1,0),(-3.5,5.05,-2.95,5.05,0,-1),(-.85,5.05,0,5.05,0,-1),(1.53,3.95,1.53,5.05,-1,0),(1.6,.55,1.6,5.05,1,0),(.93,.55,1.6,.55,0,-1),(5.1,1.42,5.1,5.05,-1,0),(1.6,5.05,2.5,5.05,0,-1),(4.4,5.05,5.1,5.05,0,-1),(0,-1,.13,-1,0,1),(.13,-3,.13,-1,1,0),(.95,-1.05,1.1,-1.05,0,1),(1.14,5.05,1.53,5.05,0,-1)): skirt(*q)
# bay windows with plantation shutters
def louvre(p,q,z0,z1,mt,pitch,wd,tilt,th=.007,d=.0):
    p,q=np.array(p,float),np.array(q,float);v=q-p;L=np.hypot(*v);a=np.arctan2(v[1],v[0]);R=rotz(a);Rx=np.array([[1,0,0],[0,np.cos(tilt),-np.sin(tilt)],[0,np.sin(tilt),np.cos(tilt)]])
    for z in np.arange(z0+pitch*.6,z1-pitch*.3,pitch):
        c=np.array([p[0],p[1],z])+R@np.array([L/2,d,0]);box(c[0]-L/2,c[1]-wd/2,z-th/2,c[0]+L/2,c[1]+wd/2,z+th/2,mt,.002,lm=False,R=R@Rx,c=c)
def shutter(p,q,z0,z1,n):
    p,q=np.array(p,float),np.array(q,float);t=.045;v=(q-p)/n;u=v/np.hypot(*v)
    for i in range(n):
        a,b=p+v*i,p+v*(i+1)
        prism(a,a+u*t,.03,z0,z1,'shut');prism(b-u*t,b,.03,z0,z1,'shut')
        mid=(z0+z1)/2
        for zz in (z0,mid-.035,z1-.07): prism(a+u*t,b-u*t,.03,zz,zz+.07,'shut')
        for y0,y1 in ((z0+.07,mid-.035),(mid+.035,z1-.07)):
            louvre(a+u*t,b-u*t,y0,y1,'shut',.058,.062,-.85,d=.015); c=(a+b)/2; prism(c-u*.005,c+u*.005,-.022,y0+.03,y1-.03,'shut',lm=False,d0=-.03)
def bay(A,Bb,C,D,rad):
    A,Bb,C,D=[np.array(x)*K for x in (A,Bb,C,D)]; zs,zt=.86,2.3
    for p,q,n in ((A,Bb,1),(Bb,C,2),(C,D,1)):
        # p->q runs east->west so right-hand side (+) is outward/south? checked by sign below
        d=q-p;nrm_=np.array([-d[1],d[0]]);ctr=(A+D)/2;sg=1 if nrm_@((p+q)/2-ctr+np.array([0,.3]))>0 else -1
        a,b=(p,q) if sg>0 else (q,p)
        prism(a,b,.12,0,zs,'wall',b=0);prism(a,b,.12,zt,H,'wall',b=0);prism(a,b,.12,H,H+.01,'cap',b=0,lm=False)
        prism(a,b,.10,zs,zt,'glass',d0=.085,b=0); u=(b-a)/np.hypot(*(b-a))
        prism(a-u*.02,b+u*.02,.05,zs-.03,zs,'trim',d0=-.12,b=.008); prism(a,b,0,0,.13,'trim',d0=-.018)
        shutter(a+u*.02,b-u*.02,zs,zt,n)
    for c in (Bb,C):
        cyl((c[0],c[1]+.035,zs),(c[0],c[1]+.035,zt),.062,'shut',n=14,lm=True,cap=False);cyl((c[0],c[1]+.06,0),(c[0],c[1]+.06,zs),.06,'wall',n=14,lm=True,cap=False);cyl((c[0],c[1]+.06,zt),(c[0],c[1]+.06,H),.06,'wall',n=14,lm=True,cap=False)
    if rad: radiator((Bb[0]+C[0])/2-.0,Bb[1]-.12,0,.95,.14,.68)
def radiator(x,s,ang,L,z0,z1,cols=2,pitch=.047,m='rad'):
    n=int(L/pitch);R=rotz(ang)
    for i in range(n):
        for j in range(cols):
            o=R@np.array([(i-(n-1)/2)*pitch,(j-(cols-1)/2)*.055,0]);cyl((x+o[0],s+o[1],z0),(x+o[0],s+o[1],z1),.0125,m,n=6,cap=False)
    a=R@np.array([L/2,0,0])
    for z in (z0,z1):
        for j in range(cols): o=R@np.array([0,(j-(cols-1)/2)*.055,0]);cyl((x-a[0]+o[0],s-a[1]+o[1],z),(x+a[0]+o[0],s+a[1]+o[1],z),.021,m,n=8)
    for sg in (-.8,.8): cyl((x+a[0]*sg,s+a[1]*sg,0),(x+a[0]*sg,s+a[1]*sg,z0),.008,'chrome',n=6)
bay((-.85,5.05),(-1.3,5.6),(-2.5,5.6),(-2.95,5.05),False); bay((4.4,5.05),(3.95,5.6),(2.95,5.6),(2.5,5.05),True)
# west window + blind
B(-3.66,-1.05,.95,-3.62,.1,2.1,'glass',0); 
for s in (-1.05,-.5,.06): B(-3.63,s,.95,-3.58,s+.04,2.1,'trim')
for z in (.95,2.06): B(-3.63,-1.05,z,-3.58,.1,z+.04,'trim')
B(-3.62,-1.08,.93,-3.46,.13,.955,'trim',.006); louvre((-3.52*K,-1.03*K),(-3.52*K,.08*K),.98,2.06,'blind',.042,.048,.75); B(-3.54,-1.04,2.04,-3.49,.09,2.1,'blind')
for s in (-.85,-.1): B(-3.497,s,.98,-3.493,s+.03,2.05,'blind',.001,lm=False)
# patio doors
B(-2.8,-1.99,0,-1.05,-1.97,2.1,'glass',0)
w=1.75/3
for i in range(3):
    a=-2.8+i*w; B(a,-1.97,0,a+.075,-1.92,2.1,'door');B(a+w-.075,-1.97,0,a+w,-1.92,2.1,'door');B(a+.075,-1.97,0,a+w-.075,-1.92,.1,'door');B(a+.075,-1.97,2.02,a+w-.075,-1.92,2.1,'door')
box(-2.77*K,-1.92*K,.95,-2.75*K,-1.89*K,1.2,'chrome',lm=False);box(-2.77*K,-1.9*K,1.08,-2.67*K,-1.88*K,1.1,'chrome',lm=False)
cyl((-2.98*K,-1.72*K,2.2),(-.88*K,-1.72*K,2.2),.014,'steel')
def curtain(e,s,w):
    u=np.linspace(0,1,70);z=np.linspace(2.2,.02,36);U,Z=np.meshgrid(u,z,indexing='ij');pin=.42+.58*np.clip(np.abs(Z-.98)/.9,0,1)**.7
    P=np.stack([e*K+(U-.5)*w*pin,s*K+.032*np.sin(U*2*np.pi*7)*(.6+.4*pin)+.0*Z,Z],-1);grid(P,'curt',uv=np.stack([U*w*2,Z],-1));P2=P.copy();P2[...,1]-=.006;grid(P2,'curt',uv=np.stack([U*w*2,Z],-1),flip=True)
    lathe(e*K,s*K,[(.0,.93),(w*.25,.935),(w*.25,1.0),(0,1.005)],'curt')
curtain(-2.86,-1.7,.34);curtain(-.98,-1.7,.34)
radiator(-3.2*K,-1.78*K,0,.38,.12,1.95)
# ---------- hall ----------
B(.22,5.07,0,.3,5.2,2.42,'trim');B(1.14,5.07,0,1.22,5.2,2.42,'trim');B(.3,5.08,0,1.14,5.14,2.02,'door',.006);B(.3,5.07,2.02,1.14,5.2,2.08,'trim');B(.3,5.12,2.08,1.14,5.14,2.42,'glass',0);B(.3,5.05,-.01,1.14,5.12,.035,'trim')
def rel(e0,e1,z0,z1,s=5.08): # raised panel moulding on the front door
    B(e0,s-.012,z0,e1,s,z1,'door',.008);B(e0+.035,s-.018,z0+.035,e1-.035,s-.01,z1-.035,'door',.012)
for a,b in ((.4,.68),(.76,1.04)): rel(a,b,.18,.62);rel(a,b,.78,1.34)
th=np.linspace(0,np.pi,24)
for R1,R0,m,d in ((.27,.09,'door',.02),(.22,.13,'glass',.026)):
    V=[];
    for t in th: V+= [(.72*K+R1*np.cos(t),5.08*K-d,1.46+R1*np.sin(t)),(.72*K+R0*np.cos(t),5.08*K-d,1.46+R0*np.sin(t))]
    add(m,V,np.tile([0,-1,0],(48,1)),[f for i in range(23) for f in ((2*i,2*i+1,2*i+3),(2*i,2*i+3,2*i+2))])
box(.6*K,5.055*K,.68,.86*K,5.07*K,.75,'black',lm=False);box(.615*K,5.05*K,.69,.845*K,5.06*K,.74,'door',lm=False);box(.36*K,5.055*K,.92,.39*K,5.07*K,1.14,'door',lm=False);box(.36*K,5.03*K,1.06,.5*K,5.045*K,1.085,'door',lm=False)
# stairs rise to the north, spindles, newel, under-stair cupboard panelling
n=13;rise=H/n*1.06;run=(3.95-.62)/n
for i in range(n):
    z=(i+1)*rise
    if z>H+.0: break
    s1=3.95-i*run; B(.97,s1-run-.02,z-.03,1.53,s1+.02,z,'trim',.008);B(.97,s1-.02,max(0,z-rise),1.53,s1,z-.03,'trim',0)
V=[(.62,0),(3.95,0),(3.95,.16),(3.95,.30),(.95,H),(.62,H)]
zz=np.array([(0,s*K,z) for s,z in V])
for x,nx in ((.93*K,-1),(.965*K,1)): p=zz.copy();p[:,0]=x;add('trim',p,np.tile([nx,0,0],(6,1)),[(0,1,2),(0,2,3),(0,3,4),(0,4,5)])
quad([(.93*K,3.95*K,0),(.965*K,3.95*K,0),(.965*K,3.95*K,.3),(.93*K,3.95*K,.3)],'trim',(0,1,0))
sl=(H-.30)/((3.95-.95)); top=lambda s:.30+(3.95-s)*sl
def rail(s0,s1,dz,w,h,m,x=.948):
    a,b=np.array([x*K,s0*K,top(s0)+dz]),np.array([x*K,s1*K,top(s1)+dz]);d=b-a;L=np.linalg.norm(d);an=np.arctan2(d[2],d[1]);R=np.array([[1,0,0],[0,np.cos(an),-np.sin(an)],[0,np.sin(an),np.cos(an)]]);box(a[0]-w/2,a[1],a[2],a[0]+w/2,a[1]+L,a[2]+h,m,.006,R=R,c=a)
rail(3.95,.98,0,.06,.05,'trim'); rail(3.95,2.2,.78,.055,.05,'trim')
for s in np.arange(3.8,2.2,-.125):
    z0=top(s)+.03;z1=min(top(s)+.785,H);h=z1-z0; lathe(.948*K,s*K,[(.017,z0),(.017,z0+h*.18),(.011,z0+h*.2),(.019,z0+h*.3),(.012,z0+h*.5),(.019,z0+h*.7),(.011,z0+h*.8),(.017,z0+h*.82),(.017,z1)],'trim',8)
B(.905,3.93,0,.99,4.015,1.2,'trim',.006);ball((.948*K,3.972*K,1.27),.062,'trim',12)
for s0,s1 in ((1.0,2.1),(2.13,3.0)): # cupboard door seams
    for s in (s0,s1): B(.927,s,.06,.931,s+.006,top(s)-.12,'cabin',0,lm=False)
for s,z in ((2.05,1.0),(2.95,.55)): ball((.918*K,s*K,z),.014,'chrome',6)
def pic(face,e,s,z0,z1,w,ix,fr='frameb',fw=.03,mt=0,d=.025):
    # face: direction the picture looks; ix atlas index (None=blank)
    q=ix%4;row=ix//4;u0,u1=(q+.02)/4,(q+.98)/4;v0,v1=1-(row+.98)/2,1-(row+.02)/2
    ax={'E':(0,1),'W':(0,-1),'S':(1,1),'N':(1,-1)}[face];h=w/2/K
    def lb(a0,a1,z0_,z1_,d0,d1,m):
        if ax[0]==0: box((e*K+ax[1]*d0),s*K+a0,z0_,(e*K+ax[1]*d1),s*K+a1,z1_,m,.003)
        else: box(e*K+a0,s*K+ax[1]*d0,z0_,e*K+a1,s*K+ax[1]*d1,z1_,m,.003)
    a=w/2;lb(-a,a,z0,z0+fw,0,d,fr);lb(-a,a,z1-fw,z1,0,d,fr);lb(-a,-a+fw,z0,z1,0,d,fr);lb(a-fw,a,z0,z1,0,d,fr)
    if mt: lb(-a+fw,a-fw,z0+fw,z1-fw,0,.006,'framew')
    i=fw+mt;dd=.008; c=[(-a+i,z0+i),(a-i,z0+i),(a-i,z1-i),(-a+i,z1-i)]; fl={'E':-1,'W':1,'S':1,'N':-1}[face]
    P=[(e*K+ax[1]*dd,s*K+x,z) if ax[0]==0 else (e*K+x,s*K+ax[1]*dd,z) for x,z in c]
    U=[(u0,v0),(u1,v0),(u1,v1),(u0,v1)];U=U if fl>0 else [(u1,v0),(u0,v0),(u0,v1),(u1,v1)]
    # viewer facing the wall sees +s to the left when wall faces east
    quad(P,'art',(ax[1],0,0) if ax[0]==0 else (0,ax[1],0),U)
pic('E',.13,2.5,1.25,1.95,.5,2);pic('E',.13,3.1,1.3,1.9,.45,1);pic('E',.13,4.35,1.2,2.0,.8,6)
# mirror and slim shelf by the door
for a in ((3.95+.18,4.86,1.22,1.36),(4.13,4.86,1.92,2.06),(4.13,4.27,1.36,1.92),(4.72,4.86,1.36,1.92)): B(1.49,a[0],a[2],1.53,a[1],a[3],'pine',.012)
B(1.52,4.27,1.36,1.528,4.72,1.92,'chrome',0); B(1.33,4.1,.86,1.53,4.92,.905,'dark',.008)
for s in (4.18,4.84):
    for o in (-.05,.05): cyl((1.43*K+o*.3,s*K+o,0),(1.43*K+o,s*K+o,.86),.006,'black',n=6)
radiator(.99*K,-1.55*K,np.pi/2*0+np.pi/2,.62,.12,1.9)if 0 else radiator(.9*K,-1.5*K,np.pi/2,.62,.12,1.95)
radiator(1.27*K,.5*K,0,.5,.15,1.95)
B(.93,-2.92,0,.952,-2.1,2.02,'door');pic('E',.13,-1.42,1.15,1.75,.62,5,'pc4',.004)
# ---------- kitchen ----------
def loc(face,front):
    def f(a0,a1,d0,d1,z0,z1,m,b=.003,**k):
        if face=='W': B(front-d1,a0,z0,front-d0,a1,z1,m,b,**k)
        if face=='E': B(front+d0,a0,z0,front+d1,a1,z1,m,b,**k)
        if face=='N': B(a0,front-d1,z0,a1,front-d0,z1,m,b,**k)
        if face=='S': B(a0,front+d0,z0,a1,front+d1,z1,m,b,**k)
    return f
def pt(face,front,a,d,z): return np.array({'W':(front-d,a,0),'E':(front+d,a,0),'N':(a,front-d,0),'S':(a,front+d,0)}[face])*K+np.array([0,0,z])
def shaker(face,front,a0,a1,z0,z1,knob=None,cup=False,m='cab',rw=.07):
    g=.0018;a0+=g;a1-=g;z0+=g;z1-=g;f=loc(face,front);f(a0,a0+rw,0,.02,z0,z1,m);f(a1-rw,a1,0,.02,z0,z1,m);f(a0+rw,a1-rw,0,.02,z0,z0+rw,m);f(a0+rw,a1-rw,0,.02,z1-rw,z1,m);f(a0+rw,a1-rw,0,.009,z0+rw,z1-rw,m,0)
    if knob: p=pt(face,front,knob[0],.02,knob[1]);q=pt(face,front,knob[0],.042,knob[1]);cyl(p,q,.006,'chrome',n=8);ball(q,.016,'chrome',7)
    if cup: 
        c=pt(face,front,(a0+a1)/2,.022,z1-.1); th=np.linspace(0,np.pi,9);u=np.linspace(-1,1,9);A,T=np.meshgrid(u,th,indexing='ij');w=.045*np.sqrt(np.clip(1-A**4,0,1));l=A*.055;o=np.sin(T)*.026*np.sqrt(np.clip(1-A**4,0,1));z=np.cos(T)*.0+np.where(T<np.pi/2,(1-np.sin(T))*.012+.006,-.02*(T/np.pi*2-1))
        X=l if face in 'NS' else o*(1 if face=='E' else -1);S=o*(1 if face=='S' else -1) if face in 'NS' else l; P=np.stack([c[0]+X,c[1]+S,c[2]+z],-1);grid(P,'chrome',False);grid(P,'chrome',False,flip=True)
zt=.88
def carcass(e0,s0,e1,s1,face,front):
    B(e0,s0,.1,e1,s1,zt,'cab',.002)
# east run (faces west), front at 4.5
FX=4.52
for s0,s1 in ((-3.65,-1.35),(-.28,.62)): B(FX,s0,.1,5.1,s1,zt,'cab',.002);B(FX+.05,s0,0,5.1,s1,.1,'cabin',0)
shaker('W',FX,-3.03,-2.62,.12,.87,(-2.67,.78));shaker('W',FX,-2.62,-2.0,.12,.87,(-2.06,.78));shaker('W',FX,-2.0,-1.36,.5,.87,cup=True);shaker('W',FX,-2.0,-1.36,.12,.5,cup=True)
shaker('W',FX,-.27,.5,.5,.87,cup=True);shaker('W',FX,-.27,.5,.12,.5,cup=True)
B(4.49,-3.65,zt,5.1,-1.36,.91,'quartz',.004);B(4.49,-.27,zt,5.1,.6,.91,'quartz',.004)
B(5.085,-1.75,.91,5.1,.1,1.55,'quartz',.002);B(5.085,-3.65,.91,5.1,-1.75,1.02,'quartz',.002)
# range cooker
c0,c1=-1.35,-.28;B(FX+.0,c0,.08,5.09,c1,.9,'steel',.006);B(FX+.06,c0,0,5.09,c1,.08,'black',0);B(FX-.01,c0,.9,5.09,c1,.915,'steel',.004);B(FX+.05,c0+.03,.915,5.05,c1-.03,.92,'gloss',0)
f=loc('W',FX);f(c0+.01,c1-.01,0,.03,.79,.89,'gloss',.004);mid=c0+.47
for i in range(8): 
    s=c0+.08+i*.125+(.05 if i>3 else 0);p=pt('W',FX,s,.03,.84);q=pt('W',FX,s,.055,.84);cyl(p,q,.021,'chrome',.018,n=12)
for a0,a1,z0,z1 in ((c0+.02,mid-.01,.46,.77),(c0+.02,mid-.01,.11,.45),(mid+.01,c1-.02,.24,.77)):
    f(a0,a1,0,.03,z0,z1,'steel',.004);f(a0+.05,a1-.05,.03,.032,z0+.05,z1-.07,'gloss',0);cyl(pt('W',FX,a0+.03,.07,z1-.035),pt('W',FX,a1-.03,.07,z1-.035),.011,'steel',n=8)
    for a in (a0+.05,a1-.05): cyl(pt('W',FX,a,.03,z1-.035),pt('W',FX,a,.07,z1-.035),.008,'steel',n=6)
f(mid+.01,c1-.02,0,.03,.11,.225,'steel',.004)
for e in (4.68,4.92):
    for s in (c0+.17,c0+.42,c0+.66,c0+.9):
        x,y=e*K,s*K;lathe(x,y,[(.045,.92),(.045,.932),(0,.934)],'black',14)
        for a in range(4): t=a*np.pi/2+.0;cyl((x+.02*np.cos(t),y+.02*np.sin(t),.948),(x+.105*np.cos(t),y+.105*np.sin(t),.948),.006,'iron',n=5)
def pan(e,s,r_,h,m,z=.955): lathe(e*K,s*K,[(0,z),(r_*.95,z),(r_,z+.01),(r_,z+h),(r_*1.03,z+h+.004),(r_*.9,z+h+.012),(r_*.5,z+h+.035),(0,z+h+.042)],m,28);lathe(e*K,s*K,[(.012,z+h+.04),(.02,z+h+.07),(0,z+h+.075)],'dark',10)
pan(4.9,-.45,.11,.09,'cream');pan(4.7,-1.18,.085,.08,'black')
# hood
cs=(c0+c1)/2*K;w=.55;x1=5.1*K
B(4.6,(cs-w)/K,1.6,5.1,(cs+w)/K,1.645,'steel',.003)
b=[(4.6*K,cs-w),(x1,cs-w),(x1,cs+w),(4.6*K,cs+w)];t=[(x1-.26,cs-.14),(x1,cs-.14),(x1,cs+.14),(x1-.26,cs+.14)]
for i in (0,2,3): j=(i+1)%4;P=np.array([(*b[i],1.645),(*b[j],1.645),(*t[j],1.93),(*t[i],1.93)]);nn=np.cross(P[1]-P[0],P[3]-P[0]);nn*=np.sign(nn[2]);quad(P,'steel',nn)
box(x1-.26,cs-.14,1.93,x1,cs+.14,H,'steel',.002)
# north run
FN=-3.03;B(3.18,-3.65,.1,FX,FN,zt,'cab',.002);B(3.18,-3.65,0,FX,FN-.05,.1,'cabin',0)
f=loc('S',FN);f(3.2,3.66,0,.03,.1,.87,'steel',.005);f(3.2,3.66,.03,.034,.77,.86,'gloss',.001);f(3.24,3.62,.03,.05,.735,.75,'steel',.003)
shaker('S',FN,3.68,4.09,.12,.87,(4.04,.78));shaker('S',FN,4.09,4.5,.12,.87,(4.14,.78))
hz=.91
for q in ((3.18,-3.65,3.8,-3.0),(4.3,-3.65,4.52,-3.0),(3.8,-3.65,4.3,-3.53),(3.8,-3.13,4.3,-3.0)): B(q[0],q[1],zt,q[2],q[3],hz,'quartz',.003)
B(3.79,-3.54,.72,4.31,-3.12,.73,'steel',0);B(3.79,-3.54,.73,3.8,-3.12,.9,'steel',0);B(4.3,-3.54,.73,4.31,-3.12,.9,'steel',0);B(3.8,-3.54,.73,4.3,-3.53,.9,'steel',0);B(3.8,-3.13,.73,4.3,-3.12,.9,'steel',0)
P=[(4.05*K,-3.58*K,.91),(4.05*K,-3.58*K,1.2)]+[(4.05*K,-3.58*K+.09-.09*np.cos(t),1.2+.09*np.sin(t)) for t in np.linspace(.3,np.pi,8)]
for a,b_ in zip(P[:-1],P[1:]): cyl(a,b_,.011,'chrome',n=8)
for o in (-.07,.07): cyl((4.05*K+o,-3.58*K,.91),(4.05*K+o,-3.58*K,.98),.012,'chrome',n=8);cyl((4.05*K+o,-3.58*K,.98),(4.05*K+o*1.7,-3.55*K,.985),.006,'chrome',n=6)
B(3.18,-3.65,.91,5.1,-3.638,1.05,'quartz',0)
# kitchen window, blind, a few pots
B(3.3,-3.8,1.05,4.75,-3.78,1.98,'glass',0)
for e in (3.3,3.76,4.24,4.7): B(e,-3.79,1.05,e+.05,-3.74,1.98,'trim')
for z in (1.05,1.93): B(3.3,-3.79,z,4.75,-3.74,z+.05,'trim')
louvre((3.32*K,-3.68*K),(4.73*K,-3.68*K),1.68,1.97,'blind',.03,.046,.5)
B(3.28,-3.75,1.03,4.77,-3.6,1.055,'trim',.006)
def plant(e,s,z,h,n,sp):
    x,y=e*K,s*K;lathe(x,y,[(0,z),(.04,z),(.052,z+.1),(.046,z+.1),(.044,z+.085),(0,z+.085)],'terra',16)
    for i in range(n):
        a=r.uniform(0,6.28);l=h*r.uniform(.5,1);o=sp*r.uniform(.3,1);u=np.linspace(0,1,6);p=np.stack([x+np.cos(a)*o*u**1.4,y+np.sin(a)*o*u**1.4*.6,z+.085+l*np.sin(u*1.7)],-1);sd=np.array([-np.sin(a),np.cos(a),0]);w_=(.022*np.sin(np.pi*np.clip(u*.9+.08,0,1)))[:,None];grid(np.stack([p-sd*w_,p+sd*w_],1),'leaf',False)
for e,h,n_,sp in ((3.5,.25,16,.12),(3.75,.35,14,.14),(3.98,.2,18,.1),(4.2,.16,20,.09),(4.42,.3,14,.1),(4.62,.2,16,.09)): plant(e,-3.67,1.055,h,n_,sp)
# tall bank facing the kitchen
TX=3.2;B(2.58,-3.65,.1,TX,-1.853,2.25,'cab',0);B(2.6,-3.65,0,TX-.04,-1.853,.1,'cabin',0)
e_=np.linspace(-3.03,-1.86,4)
for i in range(3):
    kn=e_[i]+.35 if i%2==0 else e_[i]+.04
    shaker('E',TX,e_[i],e_[i+1],.1,.88,(kn,.8));shaker('E',TX,e_[i],e_[i+1],.88,2.25,(kn,.97))
# fridge wall facing south
FS=-1.22;B(1.1,-1.85,1.84,2.06,FS,1.86,'cab');B(1.1,-1.85,1.86,2.06,-1.8,2.24,'cabin',0);B(1.1,-1.85,2.24,TX,FS,2.28,'cab');B(1.1,-1.85,0,1.12,FS,2.25,'cab');B(2.05,-1.85,0,2.07,FS,2.25,'cab');B(1.57,-1.8,1.86,1.59,FS,2.24,'cab')
B(1.135,-1.84,.02,2.04,-1.2,1.82,'black',0)
f=loc('S',-1.2);f(1.135,1.545,0,.07,.04,1.81,'steel',.012);f(1.555,2.035,0,.07,.04,1.81,'steel',.012)
for e in (1.515,1.585): cyl((e*K,-1.095*K,.75),(e*K,-1.095*K,1.4),.012,'chrome',n=8);[cyl((e*K,-1.135*K,z),(e*K,-1.095*K,z),.008,'chrome',n=6) for z in (.78,1.37)]
f(1.7,1.86,.07,.072,.86,1.12,'gloss',.001)
for a in (1.14,1.61): rbox(((a+.2)*K,-1.5*K,2.03),(.38,.5,.3),.04,'oak');
B(2.07,-1.85,.1,TX,FS,2.25,'cab',.003);B(2.07,-1.85,0,TX,FS-.05,.1,'cabin',0)
shaker('S',FS,2.08,2.44,.1,.98,(2.4,.9),rw=.06);shaker('S',FS,2.08,2.44,.98,2.24,(2.4,1.05),rw=.06)
shaker('S',FS,2.45,3.19,.1,.68,(3.12,.6));shaker('S',FS,2.45,3.19,1.7,2.24,(3.12,1.78))
f=loc('S',FS);f(2.47,3.17,0,.025,.7,1.18,'steel',.004);f(2.52,2.98,.025,.028,.76,1.06,'gloss',0);f(3.03,3.14,.025,.028,.74,1.12,'gloss',0);cyl(pt('S',FS,2.52,.06,1.11),pt('S',FS,2.98,.06,1.11),.01,'steel',n=8)
for a in (2.55,2.95): cyl(pt('S',FS,a,.02,1.11),pt('S',FS,a,.06,1.11),.007,'steel',n=6)
cyl(pt('S',FS,3.085,.027,.82),pt('S',FS,3.085,.045,.82),.022,'black',n=14)
f(2.47,3.17,0,.025,1.2,1.67,'steel',.004);f(2.56,3.08,.025,.027,1.27,1.54,'gloss',0);f(2.7,2.94,.025,.028,1.585,1.64,'gloss',0);f(2.6,3.04,.027,.075,1.27,1.29,'steel',.004)
for a in (2.6,3.04): cyl(pt('S',FS,a,.025,1.61),pt('S',FS,a,.045,1.61),.018,'chrome',n=12)
cyl(pt('S',FS,2.82,.05,1.42),pt('S',FS,2.82,.05,1.5),.028,'chrome',n=14)
# peninsula
PS=.64
B(3.02,PS,.1,FX,1.02,zt,'cab',.003);B(3.05,PS+.05,0,5.1,1.0,.1,'cabin',0);B(FX,PS-.05,.1,5.1,1.02,zt,'cab',0);B(3.0,PS-.03,zt,5.1,1.42,.91,'quartz',.005)
ed=[3.22,3.65,4.08,4.5]
for i in range(3): shaker('N',PS,ed[i],ed[i+1],.12,.87,(ed[i]+.05 if i!=1 else ed[i+1]-.05,.78))
f=loc('N',PS)
for a in (3.02,3.2): f(a,a+.018,0,.022,.1,zt,'cab')
for i in range(6): f(3.02,3.2,0,.022,.1+i*.152,.118+i*.152,'cab')
for i in range(5): f(3.038,3.2,.0,.002,.118+i*.152,.25+i*.152,'black',0)
B(3.02,1.0,.1,3.64,1.36,zt,'cab',.003);B(3.05,1.0,0,3.62,1.33,.1,'cabin',0)
f=loc('S',1.36);f(3.04,3.62,0,.03,.12,.87,'steel',.004);f(3.09,3.57,.03,.032,.17,.82,'gloss',0);cyl(pt('S',1.36,3.07,.07,.25),pt('S',1.36,3.07,.07,.74),.01,'steel',n=8)
for z in (.3,.45,.6,.72): f(3.1,3.56,.032,.036,z,z+.02,'oak',.001)
def stool(e,s):
    x,y=e*K,s*K
    rbox((x,y,.63),(.38,.36,.035),.016,'blue',seg=3)
    for a in (-.15,.15):
        cyl((x+a,y-.14,.62),(x+a*1.2,y-.17,0),.018,'blue',n=8);cyl((x+a*1.2,y+.18,0),(x+a,y+.16,1.0),.018,'blue',n=8);cyl((x+a*1.1,y-.16,.3),(x+a*1.1,y+.17,.3),.012,'blue',n=6)
    cyl((x-.17,y-.16,.2),(x+.17,y-.16,.2),.012,'blue',n=6)
    for z,h in ((.96,.08),(.8,.05)): rbox((x,y+.165,z),(.34,.022,h),.01,'blue',seg=2)
stool(4.0,1.55);stool(4.6,1.55)
# worktop: coffee machine, crock pot, fruit bowl
x,y=4.88,.18;B(x-.14,y-.15,.91,x+.14,y+.15,1.24,'steel',.012);B(x-.22,y-.14,.91,x-.12,y+.14,.955,'steel',.006);B(x-.2,y-.13,1.14,x-.13,y+.13,1.24,'steel',.01);cyl(((x-.17)*K,y*K,1.09),((x-.17)*K,y*K,1.14),.03,'chrome',n=14);cyl(((x-.17)*K,y*K,1.105),((x-.32)*K,y*K,1.095),.011,'black',n=8);lathe((x+.02)*K,y*K,[(.05,1.24),(.075,1.36),(0,1.365)],'gloss',16)
lathe(4.5*K,.98*K,[(0,.912),(.14,.912),(.17,.93),(.17,1.07),(.175,1.075),(.15,1.095),(.05,1.12),(0,1.122)],'steel',28);lathe(4.5*K,.98*K,[(.0,1.12),(.02,1.122),(.02,1.145),(0,1.15)],'black',12)
lathe(3.75*K,.95*K,[(0,.915),(.06,.915),(.16,.98),(.155,.985),(.05,.925),(0,.925)],'terra',24)
for i in range(9): a=i*.9;ball((3.75*K+.07*np.cos(a)*(i<7),.95*K+.07*np.sin(a)*(i<7),.985+.05*(i>=7)),.036,['leaf','pc2','leaf'][i%3],8)
# pendants
PEND=[(3.35,.95),(3.85,.95),(4.35,.95)]
for e,s in PEND:
    cyl((e*K,s*K,1.93),(e*K,s*K,H),.003,'iron',n=5,cap=False);lathe(e*K,s*K,[(.0,1.93),(.03,1.925),(.03,1.86),(0,1.86)],'iron',12)
    lathe(e*K,s*K,[(.03,1.9),(.035,1.84),(.05,1.8),(.095,1.75),(.115,1.69),(.118,1.58)],'cglass',28);lathe(e*K,s*K,[(0,1.655),(.025,1.67),(.033,1.7),(.026,1.74),(.012,1.79),(.012,1.86)],'bulb',14)
B(3.2,.92,H-.03,4.5,.98,H,'steel')
# clock + art on the east wall
x,y,zc=5.09*K,.05*K,1.98; y=.02*K
for R0 in (.27,.17):
    t=np.linspace(0,2*np.pi,49)
    for a,b_ in zip(t[:-1],t[1:]): cyl((x-.01,y+R0*np.cos(a),1.85+R0*np.sin(a)),(x-.01,y+R0*np.cos(b_),1.85+R0*np.sin(b_)),.008,'black',n=5,cap=False)
for i in range(12): 
    a=i*np.pi/6
    for o in (-.05,0,.05): cyl((x-.01,y+.18*np.cos(a+o),1.85+.18*np.sin(a+o)),(x-.01,y+.26*np.cos(a+o),1.85+.26*np.sin(a+o)),.005,'black',n=4,cap=False)
cyl((x-.012,y,1.85),(x-.012,y-.09,1.95),.005,'black',n=4);cyl((x-.012,y,1.85),(x-.012,y+.05,1.73),.005,'black',n=4)
pic('W',5.1,1.25,1.12,1.86,.98,4,'pc4',.004);pic('W',5.1,.5,1.3,1.68,.3,1,'frameb',.018,.05)
pic('W',5.1,4.55,1.55,2.05,.4,3,'frameb',.02,.06);pic('W',5.1,4.55,.98,1.45,.45,2,'frameb',.02,.06)
for i,z in enumerate((1.75,1.38,1.02)): pic('N',4.72,5.05,z,z+.3,.26,(0,1,6)[i],'framew',.02,.02)
pic('W',5.1,-2.55,1.35,2.0,.5,0,'framew',.025,.03)
# map mural wall
mz=H;quad([(1.601*K+.001,4.3*K,.0),(1.601*K+.001,.56*K,.0),(1.601*K+.001,.56*K,mz),(1.601*K+.001,4.3*K,mz)],'map',(1,0,0),[(0,0),(1,0),(1,1),(0,1)])
pic('N',2.1,5.05,1.35,1.85,.36,2,'frameb',.02,.05)
# ---------- dining ----------
tx,ty=3.55*K,3.05*K;tw,tl=1.0,2.3
for a in (-1,1):
    for b_ in (-1,1): box(tx+a*(tw/2-.12)-.045,ty+b_*(tl/2-.14)-.045,0,tx+a*(tw/2-.12)+.045,ty+b_*(tl/2-.14)+.045,.72,'pine',.008)
box(tx-tw/2+.03,ty-tl/2+.03,.70,tx+tw/2-.03,ty+tl/2-.03,.745,'pine')
def cloth(tx,ty,tw,tl,z):
    h=.012;n1,n2=26,60;U,V=np.meshgrid(np.linspace(-.5,.5,n1),np.linspace(-.5,.5,n2),indexing='ij');P=np.stack([tx+U*tw,ty+V*tl,np.full_like(U,z)],-1);grid(P,'cloth',uv=P[...,:2],flip=False)
    per=[];cor=.03
    m=300;L=2*(tw+tl);s=np.linspace(0,L,m,endpoint=False);pts=[];nr=[]
    for q in s:
        if q<tw: pts.append((-tw/2+q,-tl/2));nr.append((0,-1))
        elif q<tw+tl: pts.append((tw/2,-tl/2+q-tw));nr.append((1,0))
        elif q<2*tw+tl: pts.append((tw/2-(q-tw-tl),tl/2));nr.append((0,1))
        else: pts.append((-tw/2,tl/2-(q-2*tw-tl)));nr.append((-1,0))
    pts=np.array(pts);nr=np.array(nr,float);cd=np.min([np.hypot(pts[:,0]-a*tw/2,pts[:,1]-b_*tl/2) for a in(-1,1) for b_ in (-1,1)],0);k_=np.ones(9)/9
    nr=np.stack([np.convolve(np.r_[nr[-4:,i],nr[:,i],nr[:4,i]],k_,'valid') for i in (0,1)],-1)
    v=np.linspace(0,1,14);wv=np.sin(s*17+np.sin(s*5)*1.3)*.5+.5;drop=.24+.13*np.exp(-(cd/.12)**2)
    P=np.zeros((m,14,3))
    for j,t in enumerate(v):
        off=.004+.018*min(1,t*6)+t*(.028*wv+.05*np.exp(-(cd/.14)**2));P[:,j,0]=tx+pts[:,0]+nr[:,0]*off;P[:,j,1]=ty+pts[:,1]+nr[:,1]*off;P[:,j,2]=z-drop*t**1.0-(0 if t else -.0)
    UV=np.stack([np.repeat(s[:,None],14,1),P[...,2]],-1);UV=np.concatenate([UV,UV[:1]+[L,0]]);P=np.concatenate([P,P[:1]]);grid(P,'cloth',uv=UV,flip=True);Q=P-0;grid(Q*[1,1,1]-np.concatenate([np.c_[nr,0*s],np.c_[nr,0*s][:1]])[:,None]*.003,'cloth',uv=UV)
cloth(tx,ty,tw+.03,tl+.03,.757)
for i,(a,b_) in enumerate(((-.28,-.75),(-.28,0),(-.28,.72),(.28,-.75),(.28,0),(.28,.72))):
    x,y=tx+a,ty+b_;lathe(x,y,[(0,.76),(.09,.76),(.15,.773),(.148,.777),(.09,.766),(0,.766)],'chrome',28);lathe(x,y,[(0,.77),(.07,.77),(.115,.786),(.112,.79),(.07,.776),(0,.776)],'cream',24);an=.5+i*.7;d=np.array([np.cos(an),np.sin(an),0]);c=np.array([x,y,.805]);cyl(c-d*.06,c+d*.06,.022,'red',n=12);cyl(c+d*.06,c+d*.085,.01,'red',.03,n=12);cyl(c-d*.06,c-d*.085,.01,'red',.03,n=12)
def chair(e,s,a,hat=True):
    # local: seat centre origin, faces +y (toward table) before rotation
    R=rotz(a);o=np.array([e*K,s*K,0])
    def T(P): return np.asarray(P)@R.T+o
    c=T([0,0,.44]);rbox(c,(.48,.5,.10),.045,'teal',R=R,puff=.012)
    t=np.linspace(-1,1,61);hw,hb,hf=.265,.24,.26;pr=.12
    path=[];
    seg=np.array([[-hw,hf],[-hw,-hb+pr],[-hw+pr*.29,-hb+pr*.29],[-hw+pr,-hb],[hw-pr,-hb],[hw-pr*.29,-hb+pr*.29],[hw,-hb+pr],[hw,hf]]);sl_=np.r_[0,np.cumsum(np.hypot(*np.diff(seg,axis=0).T))];sl_=sl_/sl_[-1]*2-1
    px,py=np.interp(t,sl_,seg[:,0]),np.interp(t,sl_,seg[:,1])
    top_=.60+.27/(1+np.exp((np.abs(t)-.47)*17));bot=.37;v=np.linspace(0,1,14);nx=np.gradient(py);ny=-np.gradient(px);l=np.hypot(nx,ny);nx,ny=nx/l,ny/l
    def shell(off,t0,t1,z0f,z1f,m,fl):
        k_=(t>=t0)&(t<=t1);P=np.zeros((k_.sum(),14,3));z0=z0f[k_];z1=z1f[k_]
        for j,q in enumerate(v): z=z0+(z1-z0)*q;lean=np.clip(z-.45,0,1)*.24*np.clip(1-np.abs(t[k_])/.62,0,1)**.7;P[:,j]=np.stack([(px[k_]+nx[k_]*off*-1),(py[k_]+ny[k_]*off*-1)-lean,z],-1)
        uv=np.stack([np.repeat((t[k_]*.75)[:,None],14,1),P[...,2]],-1);grid(T(P.reshape(-1,3)).reshape(P.shape),m,uv=uv,flip=fl);return P
    q_=np.full_like(t,bot)
    sgn=1
    Pi=shell(.03*sgn,-1,1,q_,top_,'tealq',True);Po=shell(-.03*sgn,-1,1,q_,top_,'teal',False)
    # rounded top edge
    for A,Bn in ((Pi[:,-1],Po[:,-1]),(Pi[:,0],Po[:,0])):
        up=1 if A is not None and A[0,2]>.5 else -1;w_=np.linspace(0,np.pi,7);C=(A+Bn)/2;D=(A-Bn)/2;G=C[:,None]+D[:,None]*np.cos(w_)[None,:,None]+np.array([0,0,.022*up])*np.sin(w_)[None,:,None];grid(T(G.reshape(-1,3)).reshape(G.shape),'teal');grid(T(G.reshape(-1,3)).reshape(G.shape),'teal',flip=True)
    for i in (0,-1):
        w_=np.linspace(0,np.pi,7);C=(Pi[i]+Po[i])/2;D=(Pi[i]-Po[i])/2;G=C[:,None]+D[:,None]*np.cos(w_)[None,:,None]+np.array([0,.02,0])*np.sin(w_)[None,:,None];grid(T(G.reshape(-1,3)).reshape(G.shape),'teal');grid(T(G.reshape(-1,3)).reshape(G.shape),'teal',flip=True)
    if hat:
        z1=top_+.014;a_=shell(.042,-.44,.44,top_*0+.68,z1,'red',True);b_=shell(-.042,-.44,.44,top_*0+.68,z1,'red',False)
        w_=np.linspace(0,np.pi,7);C=(a_[:,-1]+b_[:,-1])/2;D=(a_[:,-1]-b_[:,-1])/2;G=C[:,None]+D[:,None]*np.cos(w_)[None,:,None]+np.array([0,0,.04])*np.sin(w_)[None,:,None];grid(T(G.reshape(-1,3)).reshape(G.shape),'red');grid(T(G.reshape(-1,3)).reshape(G.shape),'red',flip=True)
        shell(.052,-.45,.45,top_*0+.635,top_*0+.70,'white',True );shell(-.052,-.45,.45,top_*0+.635,top_*0+.70,'white',False)
    for x,y in ((-1,1),(1,1),(-1,-1),(1,-1)): p=T([[x*.17,y*.17,.40],[x*.23,y*.25,0]]);cyl(p[0],p[1],.017,'black',.009,n=10)
chair(2.72,2.25,-np.pi/2+.12);chair(2.70,3.02,-np.pi/2-.05);chair(2.72,3.78,-np.pi/2+.2)
# tufted upholstery
def tuft(L,prof,frame,m,cell=(.17,.15),amp=.022,lm=True,cap=True,rows=(0,1),flip=False):
    # prof: (d,z) polyline; frame(u,d,z)->xyz ; tufting inside rows fraction of profile length
    pr=np.array(prof,float);l=np.r_[0,np.cumsum(np.hypot(*np.diff(pr,axis=0).T))];nv=max(8,int(l[-1]/.022));q=np.linspace(0,l[-1],nv);d=np.interp(q,l,pr[:,0]);z=np.interp(q,l,pr[:,1]);k_=np.array([.25,.5,.25]);
    for _ in range(2): d[1:-1]=np.convolve(d,k_,'valid');z[1:-1]=np.convolve(z,k_,'valid')
    nd=-np.gradient(z);nz=np.gradient(d);h=np.hypot(nd,nz);nd/=h;nz/=h
    nu=max(8,int(L/.022));u=np.linspace(0,L,nu);U,Q=np.meshgrid(u,q,indexing='ij');a=U/cell[0];b_=(Q)/cell[1];f=np.abs(np.sin(np.pi*(a+b_)/1))*np.abs(np.sin(np.pi*(a-b_)/1));h=amp*(f**.45-.55)
    fr=q/l[-1];ms=np.clip(np.minimum((fr-rows[0])*12,(rows[1]-fr)*12),0,1);h=h*ms[None]*np.clip(np.minimum(U,L-U)/.05,0,1)
    P=frame(U,d[None]+nd[None]*h,z[None]+nz[None]*h);grid(P,m,lm,uv=np.stack([U,Q],-1),flip=flip)
    if cap:
        for i,uu in ((0,0),(-1,L)):
            c=P[i].mean(0);V=np.vstack([P[i],[c]]);n_=(P[0,0]-P[-1,0])*(1 if i==0 else -1);add(m,V,np.tile(n_,(len(V),1)),[(j,(j+1)%nv,nv) for j in range(nv)],np.c_[np.r_[d,d.mean()],np.r_[z,z.mean()]],lm)
def flip_auto(P): pass
def chester(e0,s0,e1,s1,nseat,m='sofa',arms=(1,1)):
    # sofa against the west wall facing east
    x0,x1,y0,y1=e0*K,e1*K,s0*K,s1*K;ar=.2
    box(x0+.02,y0+.03,.07,x1-.03,y1-.03,.27,m,.02)
    for y in (y0+.1,y1-.1):
        for x in (x0+.1,x1-.09): cyl((x,y,.07),(x,y,0),.03,'dark',.02,n=10)
    th=np.linspace(-.35*np.pi,1.15*np.pi,14)
    back=[(0.30,.30),(.26,.45),(.215,.60)]+[(.135+.10*np.cos(t),.69+.095*np.sin(t)) for t in np.linspace(-.2,np.pi*1.1,14)]+[(.03,.55),(.02,.1)]
    fr=lambda U,d,z:np.stack([x0+d,y0+U,z+0*U],-1)
    tuft(y1-y0,back,fr,m,rows=(.02,.62),flip=False)
    arm=[(.17,.27),(.17,.47)]+[(.105+.10*np.cos(t),.56+.085*np.sin(t)) for t in np.linspace(-.5,np.pi*1.25,16)]+[(.045,.45),(.04,.08)]
    Lx=x1-x0-.12
    if arms[0]: tuft(Lx,arm,lambda U,d,z:np.stack([x0+.12+U,y0+d,z+0*U],-1),m,rows=(.12,.6),flip=True)
    if arms[1]: tuft(Lx,arm,lambda U,d,z:np.stack([x0+.12+U,y1-d,z+0*U],-1),m,rows=(.12,.6))
    a0,a1=y0+(ar if arms[0] else .03),y1-(ar if arms[1] else .03);w_=(a1-a0)/nseat
    for i in range(nseat): rbox((x0+.27+(x1-x0-.27)/2,a0+w_*(i+.5),.36),(x1-x0-.27,w_-.006,.19),.05,'sofad',puff=.022)
def pillow(e,s,z,w,h,az,tilt,m,t=.13):
    R=rotz(az)@np.array([[1,0,0],[0,np.cos(tilt),-np.sin(tilt)],[0,np.sin(tilt),np.cos(tilt)]]);n=17;a=np.linspace(-1,1,n);U,V=np.meshgrid(a,a,indexing='ij');b_=(np.clip(1-U**2,0,1)*np.clip(1-V**2,0,1))**.38
    sh=1-.06*(1-np.abs(U*V))*np.maximum(np.abs(U),np.abs(V))**6
    for sg in (1,-1): P=np.stack([U*w/2*sh,sg*b_*t/2,V*h/2*sh],-1);grid((P.reshape(-1,3)@R.T+np.array([e*K,s*K,z])).reshape(P.shape),m,uv=np.stack([U*w/2,V*h/2],-1),flip=sg>0)
chester(-3.48,1.42,-2.55,4.15,3);chester(-3.48,-1.2,-2.55,.72,2)
qp=np.pi/2
pillow(-3.02,1.85,.62,.46,.46,qp+.15,.35,'pc3');pillow(-3.0,2.35,.6,.42,.42,qp-.2,.4,'pc4');pillow(-3.02,3.72,.6,.42,.38,qp+.2,.4,'pc2');pillow(-3.02,.3,.61,.45,.42,qp-.1,.35,'pc1');pillow(-3.0,-.75,.6,.42,.42,qp+.2,.35,'pc4')
# bench sofa in the dining room, faces west
bx,b0,b1=5.08*K,1.95*K,4.1*K
box(bx-.66,b0,.16,bx-.02,b1,.3,'navy',.02)
rbox((bx-.40,(b0+b1)/2,.38),(.56,b1-b0,.17),.05,'navy',puff=.01)
tuft(b1-b0,[(.16,.36),(.13,.55),(.09,.78),(.06,.87),(.02,.88),(0,.84),(0,.2)],lambda U,d,z:np.stack([bx-.01-d,b0+U,z+0*U],-1),'navy',cell=(.22,.2),amp=.02,rows=(.02,.5),flip=True)
for y in (b0+.1,b1-.1):
    for x in (bx-.6,bx-.1): cyl((x,y,.17),(x,y,0),.02,'dark',.012,n=8)
pillow(4.72,2.5,.62,.42,.40,-qp+.1,.35,'pc1');pillow(4.72,3.5,.62,.42,.40,-qp-.15,.35,'pc1')
# fur-throw ottoman + green armchair + rug
rbox((-1.95*K,2.62*K,.235),(1.12,.98,.45),.10,'fur',puff=.02,seg=6)
B(-2.6,.75,0,-1.2,2.1,.012,'rib',.004);B(-1.5,-1.0,0,-.92,.95,.014,'jute',.005)
def armchair(e,s,a):
    R=rotz(a);o=np.array([e*K,s*K,0]);T=lambda p:np.array(p,float)@R.T+o
    rbox(T([0,.02,.37]),(.62,.62,.17),.06,'green',R=R,puff=.02)
    t=-.22;Rb=R@np.array([[1,0,0],[0,np.cos(t),-np.sin(t)],[0,np.sin(t),np.cos(t)]]);rbox(T([0,.36,.63]),(.60,.13,.62),.06,'green',R=Rb@np.eye(3),puff=.02)
    for sg in (-1,1): rbox(T([sg*.285,.30,.66]),(.07,.17,.46),.034,'green',R=Rb)
    for x,y in ((-1,-1),(1,-1),(-1,1),(1,1)): p=T([[x*.22,y*.2,.3],[x*.27,y*.27,0]]);cyl(p[0],p[1],.024,'pine',.013,n=10)
    
armchair(-1.6,1.6,.12)
pillow(-1.62,1.68,.58,.42,.30,.12,.25,'pc4',.1)
# carved coffee table
def leg(x,y,h,m,R=.05): lathe(x,y,[(0,0),(R*.8,0),(R*.95,.03),(R*.8,.07),(R*.95,h*.35),(R*1.05,h*.55),(R*.75,h*.66),(R*1.1,h*.7),(R*1.1,h*.76),(R*.8,h*.8),(R*.95,h*.84),(R*.95,h)],m,18)
x0,x1,y0,y1=-2.2*K,-1.32*K,3.62*K,5.0*K
for x in (x0+.08,x1-.08):
    for y in (y0+.08,y1-.08): leg(x,y,.36,'sage',.055)
for q in ((x0,y0,x1,y0+.08),(x0,y1-.08,x1,y1),(x0,y0+.08,x0+.08,y1-.08),(x1-.08,y0+.08,x1,y1-.08)): box(q[0],q[1],.32,q[2],q[3],.45,'sage',.006)
xm=(x0+x1)/2;box(xm-.025,y0+.08,.42,xm+.025,y1-.08,.448,'sage')
for i in (1,2): y=y0+(y1-y0)*i/3;box(x0+.08,y-.025,.42,x1-.08,y+.025,.448,'sage')
box(x0+.05,y0+.05,.40,x1-.05,y1-.05,.43,'iron',0)
for x in (x0,x1-.13): box(x-.002,y0-.003,.37,x+.132,y0+.01,.385,'black',lm=False)
rbox((xm,(y0+y1)/2+.1,.475),(.42,.42,.045),.012,'sage',seg=2);lathe(xm,(y0+y1)/2+.1,[(0,.5),(.115,.5),(.12,.51),(.12,.62),(.11,.632),(.06,.622),(0,.62)],'cream',28)
# corner cabinet in the bay
B(-2.3,5.12,.05,-1.5,5.5,.5,'cream',.006);B(-2.33,5.09,.5,-1.47,5.53,.535,'oak',.008);B(-2.24,5.115,.22,-1.56,5.122,.47,'black',0);B(-2.24,5.105,.06,-1.56,5.121,.2,'cream',.004);ball((-1.9*K,5.1*K,.13),.012,'iron',6)
# TV wall
B(-.075,3.2,1.15,-.03,4.32,1.80,'black',.006);
qx=-.0765*K-.001;add('tv',[(qx,3.22*K,1.175),(qx,4.3*K,1.175),(qx,4.3*K,1.78),(qx,3.22*K,1.78)],np.tile([-1,0,0],(4,1)),[(0,1,2),(0,2,3)],[(.245,.6),(.005,.6),(.005,.93),(.245,.93)],False)
B(-.2,3.05,.88,0,4.55,.925,'oak',.006);B(-.16,3.55,.925,-.06,4.4,.985,'black',.012);radiator(-.07*K,3.8*K,qp,1.05,.14,.76)
lathe(-.38*K,4.75*K,[(0,0),(.2,0),(.215,.02),(.215,.5),(.2,.52),(0,.52)],'gold',32,True)
lathe(-.38*K,4.75*K,[(0,.52),(.06,.52),(.085,.6),(.08,.7),(.05,.76),(.055,.78),(.04,.775),(0,.7)],'pc4',20)
for i in range(46):
    a=r.uniform(0,6.28);l=r.uniform(.25,.5);sp=r.uniform(.05,.2);b0_=np.array([-.38*K,4.75*K,.72]);b1_=b0_+[sp*np.cos(a),sp*np.sin(a),l];b1_[0]=min(b1_[0],-.03);b1_[1]=min(b1_[1],5.0*K);cyl(b0_,b1_,.0018,'bark',n=4,cap=False);ball(b1_,r.uniform(.012,.034),['pc3','pc1','cream'][i%3],6)
# console with turned legs
x0,x1,y0,y1=-.36*K,-.03,1.0*K,2.15*K
for x in (x0+.05,x1-.05):
    for y in (y0+.06,y1-.06): leg(x,y,.6,'sage',.03)
box(x0+.02,y0+.02,.6,x1,y1-.02,.76,'sage');box(x0-.01,y0,.76,x1,y1,.785,'sage',.006)
for a,b_ in ((y0+.08,(y0+y1)/2-.02),((y0+y1)/2+.02,y1-.08)): box(x0+.012,a,.63,x0+.03,b_,.74,'sage',.005);ball((x0,(a+b_)/2,.685),.013,'sage',7)
lathe(-.19*K,1.95*K,[(0,.785),(.06,.785),(.055,.8),(.012,.82),(.012,.87),(0,.87)],'iron',16);ball((-.19*K,1.95*K,.99),.115,'pc2',14)
pic('W',0,1.6,1.25,1.95,.55,6,'frameb',.025,.06)
for s,i in ((1.2,1),(1.45,0),(1.7,3)): pic('W',-.12,s,.785,1.0,.16,i,'framew',.018)
# pine table with monitor
x0,x1,y0,y1=-2.28*K,-1.62*K,-.75*K,.62*K
rbox(((x0+x1)/2,(y0+y1)/2,.45),(x1-x0,y1-y0,.045),.02,'pine',seg=3);box(x0+.06,y0+.06,.33,x1-.06,y1-.06,.43,'pine')
for x in (x0+.07,x1-.07):
    for y in (y0+.08,y1-.08): box(x-.04,y-.04,0,x+.04,y+.04,.43,'pine',.006)
mx,my=-1.86*K,-.12*K;box(mx-.02,my-.36,.62,mx+.02,my+.36,1.05,'black',.006)
t=np.linspace(0,2*np.pi,41)
for a,b_ in zip(t[:-1],t[1:]): cyl((mx+.028,my+.14*np.cos(a),.83+.14*np.sin(a)),(mx+.028,my+.14*np.cos(b_),.83+.14*np.sin(b_)),.007,'ring',n=5,cap=False)
cyl((mx+.02,my,.83),(mx+.12,my,.8),.02,'black',n=10);cyl((mx+.12,my,.8),(mx+.14,my,.47),.02,'black',n=10);box(mx+.08,my-.06,.472,mx+.18,my+.06,.485,'black')
box(x0+.12,y1-.42,.473,x0+.40,y1-.12,.53,'framew',.008);lathe(x0+.26,y1-.27,[(.055,.53),(.055,.533),(0,.533)],'black',20)
box(x0+.1,my-.2,.473,x0+.22,my+.2,.485,'framew',.004)
# shelves + tree of life
for e in (-.86,-.08): B(e,-1.83,0,e+.03,-1.52,1.02,'blue')
for z in (.1,.4,.7,1.0): B(-.86,-1.83,z,-.05,-1.52,z+.025,'blue')
pic('S',-.3,-1.6,1.03,1.38,.42,6,'oak',.02);pic('S',-.7,-1.7,1.03,1.3,.3,2,'frameb',.01);pic('S',-.6,-1.68,.43,.63,.16,1,'framew',.015)
lathe(-.25*K,-1.65*K,[(0,.725),(.05,.725),(.06,.77),(.03,.84),(.035,.86),(0,.85)],'terra',16);lathe(-.6*K,-1.65*K,[(0,.725),(.06,.725),(.07,.78),(0,.79)],'gold',16)
def twig(x,z,a,l,w):
    if l<.035: return
    x2,z2=x+np.cos(a)*l,z+np.sin(a)*l;cyl((x,-1.835*K,z),(x2,-1.835*K,z2),w,'iron',w*.75,n=5,cap=False)
    if l<.09: ball((x2,-1.835*K,z2),.02,'iron',5,sc=(1,.25,.7))
    for o in (-.55,.5): twig(x2,z2,a+o+r.normal()*.12,l*.74,w*.72)
twig(-.42*K,1.45,np.pi/2,.13,.012);twig(-.42*K,1.52,.55,.12,.009);twig(-.42*K,1.52,np.pi-.55,.12,.009)
for i in range(3): pic('E',-3.5,(1.95,2.65,3.35)[i],1.35,1.88,.42,(2,0,2)[i],'frameb',.025,.05)
pic('E',-3.5,.42,1.35,1.85,.72,6,'pc2',.004);pic('N',-3.2,5.05,1.35,1.8,.36,7,'pc2',.004)
# corner lamp
lathe(-3.3*K,4.45*K,[(0,.5),(.17,.5),(.17,.525),(0,.525)],'dark',20);cyl((-3.3*K,4.45*K,0),(-3.3*K,4.45*K,.5),.02,'black');cyl((-3.38*K,4.5*K,.52),(-3.38*K,4.5*K,1.25),.008,'steel');cyl((-3.38*K,4.5*K,1.25),(-3.28*K,4.5*K,1.25),.008,'steel');lathe(-3.28*K,4.5*K,[(.02,1.25),(.03,1.2),(.0,1.2)],'steel',12);lathe(-3.28*K,4.5*K,[(.05,1.2),(.055,1.02)],'cglass',18);ball((-3.28*K,4.5*K,1.12),.026,'bulb',9)
# sideboard
sx0,sx1,sy0,sy1=1.62*K,2.06*K,1.78*K,3.82*K
box(sx0,sy0+.03,.14,sx1-.02,sy1-.03,.80,'cream',.004);box(sx0,sy0,.80,sx1+.015,sy1,.84,'dark',.01)
for y in (sy0+.2,sy1-.2): box(sx0+.02,y-.05,.02,sx1-.02,y+.05,.14,'cream',.012);box(sx0+.0,y-.055,0,sx1+.02,y+.055,.05,'cream',.012)
f=loc('E',(sx1-.02)/K);yy=np.linspace((sy0+.05)/K,(sy1-.05)/K,6)
for i in range(5):
    a0,a1=yy[i]+.006,yy[i+1]-.006
    if i==2:
        for z0,z1 in ((.18,.38),(.39,.58),(.59,.78)): f(a0,a1,0,.016,z0,z1,'cream',.006);p=pt('E',(sx1-.02)/K,(a0+a1)/2,.022,(z0+z1)/2);t=np.linspace(0,2*np.pi,13);[cyl(p+[0,.025*np.cos(u),.025*np.sin(u)-.01],p+[0,.025*np.cos(v),.025*np.sin(v)-.01],.004,'iron',n=4,cap=False) for u,v in zip(t[:-1],t[1:])]
    else:
        f(a0,a1,0,.012,.18,.78,'cream',.004);f(a0+.045,a1-.045,.012,.02,.24,.72,'cream',.008)
        if i in (0,4):
            for zc in (.36,.6):
                p=pt('E',(sx1-.02)/K,(a0+a1)/2,.02,zc)
                for u in np.linspace(0,2*np.pi,8,endpoint=False): ball(p+[0,.045*np.cos(u),.06*np.sin(u)],.018,'cream',6,sc=(.5,1,1.5))
        h=a0+.02 if i%2 else a1-.02;p=pt('E',(sx1-.02)/K,h,.02,.5);cyl(p+[.012,0,-.08],p+[.012,0,.08],.007,'iron',n=6);[ball(p+[.004,0,q],.015,'iron',6) for q in (-.085,.085)]
        o=a1-.01 if i%2 else a0+.01;sg=-1 if i%2 else 1
        for z in (.26,.7): p=pt('E',(sx1-.02)/K,o,.016,z);cyl(p,p+[0,sg*.13,0],.007,'iron',.003,n=5);ball(p+[0,sg*.08,0],.014,'iron',5)
pic('E',1.68,2.45,.845,1.55,.52,0,'framew',.03,0);pic('E',1.72,3.15,.845,1.08,.17,6,'framew',.018);pic('E',1.72,3.5,.845,1.1,.18,1,'framew',.018)
lathe(1.85*K,1.95*K,[(0,.842),(.055,.842),(.06,.86),(.06,.99),(.03,1.04),(.016,1.07),(.016,1.13),(0,1.13)],'cglass',20)
for i in range(26): a=i*.8;ball((1.85*K+.035*np.cos(a),1.95*K+.035*np.sin(a),.855+i*.006),.0035,'fairy',5)
lathe(1.86*K,2.85*K,[(0,.842),(.05,.842),(.11,.9),(.1,.9),(.05,.86),(0,.86)],'pc4',16)
for i in range(8): a=i*.8;ball((1.86*K+.055*np.cos(a),2.85*K+.055*np.sin(a),.9),.024,'dark',7)
# stove
x0,x1,y0,y1=1.68*K,2.2*K,4.32*K,4.9*K
box(x0,y0,.1,x1,y1,.7,'black',.02);box(x0-.03,y0-.04,.7,x1+.05,y1+.04,.735,'black',.01);box(x0,y0-.03,.04,x1+.05,y1+.03,.1,'black',.01)
f=loc('E',x1/K);f(y0/K+.06,y1/K-.06,0,.02,.16,.64,'black',.008);f(y0/K+.1,y1/K-.1,.02,.022,.24,.56,'gloss',.002)
for a in (.33,.5,.67): f(y0/K+(y1-y0)/K*a-.006,y0/K+(y1-y0)/K*a+.006,.02,.03,.22,.58,'black',.003)
for x in (x0+.05,x1-.02):
    for y in (y0+.04,y1-.04): cyl((x,y,0),(x,y,.05),.025,'black',n=8)
B(1.6,4.3,.735,1.62,4.95,H,'wall',0) if 0 else None
# black drawers, tripod lamp
B(4.62,4.28,.04,5.08,4.78,.78,'black',.006)
for i in range(4): f=loc('W',4.62);f(4.3,4.76,0,.015,.07+i*.175,.235+i*.175,'black',.005);ball(((4.6)*K,4.53*K,.155+i*.175),.012,'chrome',6)
lx,ly=4.45*K,4.86*K
for i in range(3): a=i*2.094+.4;cyl((lx,ly,.92),(lx+.22*np.cos(a),min(ly+.2*np.sin(a),5.0*K),0),.016,'dark',.012,n=8)
cyl((lx,ly,.9),(lx,ly,1.08),.012,'black');d=np.array([-.9,-.42,0]);cyl(np.array([lx,ly,1.18])-d*.09,np.array([lx,ly,1.18])+d*.09,.115,'black',n=22);cyl(np.array([lx,ly,1.18])+d*.09,np.array([lx,ly,1.18])+d*.12,.12,'iron',.13,n=22)
# ceiling fittings
for e,s in ((-1.75,3.0),): lathe(e*K,s*K,[(.0,H-.05),(.13,H-.05),(.13,H)],'black',24);[ (cyl((e*K+.075*np.cos(a),s*K+.075*np.sin(a),H-.15),(e*K+.075*np.cos(a),s*K+.075*np.sin(a),H-.05),.012,'black',n=8),lathe(e*K+.075*np.cos(a),s*K+.075*np.sin(a),[(.04,H-.14),(.045,H-.33)],'cglass',14),ball((e*K+.075*np.cos(a),s*K+.075*np.sin(a),H-.22),.028,'bulb',8)) for a in (0,2.1,4.2)]
SPOTS=[(-1.7,-.35),(.55,-.2),(3.85,-1.2),(3.4,3.0),(3.85,-2.7)]
for e,s in SPOTS: lathe(e*K,s*K,[(0,H-.05),(.13,H-.05),(.15,H-.03),(.15,H)],'shade',28)
lathe(.75*K,4.4*K,[(.09,H-.18),(.15,H-.40)],'shade',28);cyl((.75*K,4.4*K,H-.2),(.75*K,4.4*K,H),.004,'black',n=5)
# ---------- Christmas tree ----------
cx,cy=3.45*K,4.98*K
cyl((cx,cy,0),(cx,cy,2.1),.035,'bark',.008,n=10);lathe(cx,cy,[(0,0),(.17,0),(.2,.2),(0,.2)],'gift1',20)
V=[];N=[];F=[];tips=[]
def needles(a,b_,n,l):
    a,b_=np.array(a),np.array(b_);d=b_-a;L=np.linalg.norm(d);d/=L;u=np.cross(d,[0,0,1.]);u/=np.linalg.norm(u)+1e-9;v_=np.cross(u,d)
    t=np.linspace(.0,1,n);an=np.arange(n)*2.4+r.uniform(0,6);o=np.cos(an)[:,None]*u+np.sin(an)[:,None]*v_
    p=a+d*L*t[:,None];dirn=o*.85+d*.75;dirn/=np.linalg.norm(dirn,axis=1,keepdims=True);sd=np.cross(dirn,d);sd/=np.linalg.norm(sd,axis=1,keepdims=True);ln=l*r.uniform(.75,1.15,n)[:,None]
    k0=sum(len(x) for x in V);V.append(np.stack([p-sd*.0035,p+sd*.0035,p+dirn*ln],1).reshape(-1,3));nn=np.array([0,0,.55])+dirn*.6+(p-[cx,cy,1.])*.6;N.append(np.repeat(nn,3,0));F.append(k0+np.arange(3*n).reshape(-1,3))
nb=0
for z in np.arange(.22,2.0,.052):
    R0=.70*(1-(z-.15)/1.98)**.85+.03;m_=max(5,int(R0*19))
    for i in range(m_):
        a=i*2*np.pi/m_+r.uniform(0,.5)+z*9;L=R0*r.uniform(.82,1.08);y_=cy+np.sin(a)*L
        if y_>5.45*K: L*=.75
        b0_=np.array([cx,cy,z+.05]);b1_=np.array([cx+np.cos(a)*L,cy+np.sin(a)*L,z-.10*L+r.uniform(-.03,.03)]);s_=.25 if L>.3 else .1
        needles(b0_+(b1_-b0_)*s_,b1_,int(L*105)+14,.05);tips.append(b1_)
        side=np.array([-np.sin(a),np.cos(a),0])
        for fr_ in (.45,.62,.78,.9):
            if L<.2: continue
            for sg in (-1,1): p=b0_+(b1_-b0_)*fr_;q=p+(np.array([np.cos(a),np.sin(a),0])*.6+side*sg*.75)*L*.34*(1.25-fr_)*1.3+[0,0,-.015];needles(p,q,int(np.linalg.norm(q-p)*115)+9,.042)
add('needle',np.vstack(V),np.vstack(N),np.vstack(F),None,False);print('needles',sum(map(len,F)))
for i in range(210):
    z=r.uniform(.25,2.02);R0=(.70*(1-(z-.15)/1.98)**.85+.03)*r.uniform(.8,1.0);a=r.uniform(0,6.28);ball((cx+np.cos(a)*R0,cy+np.sin(a)*R0,z),.0075,'fairyr' if z<.85 and r.random()<.75 else 'fairy',5)
for i in range(46):
    z=r.uniform(.35,1.85);R0=(.70*(1-(z-.15)/1.98)**.85+.03)*.99;a=-np.pi/2+r.normal()*1.15;q=np.array([cx+np.cos(a)*R0,cy+np.sin(a)*R0,z-.05]);m_=['bau1','bau2','bau3','bau1','oak'][i%5];ball(q,r.uniform(.026,.042),m_,10);cyl(q,q+[0,0,.06],.0015,'gold',n=4,cap=False)
lathe(cx,cy,[(.0,2.04),(.075,2.02),(.02,2.16),(.022,2.2),(0,2.225)],'white',18)
for e,s,w_,d_,h_,a,m_ in ((2.75,4.75,.36,.28,.2,.3,'gift1'),(2.95,4.45,.3,.24,.14,-.3,'gift2'),(4.05,4.72,.32,.3,.24,.2,'gift1'),(3.75,4.4,.26,.2,.12,.6,'gift2')):
    R=rotz(a);c=(e*K,s*K,0);box(c[0]-w_/2,c[1]-d_/2,.001,c[0]+w_/2,c[1]+d_/2,h_,m_,.004,R=R,c=c);rb='gift2' if m_=='gift1' else 'gift1';box(c[0]-.015,c[1]-d_/2-.002,0,c[0]+.015,c[1]+d_/2+.002,h_+.002,rb,.001,R=R,c=c,lm=False);box(c[0]-w_/2-.002,c[1]-.015,0,c[0]+w_/2+.002,c[1]+.015,h_+.002,rb,.001,R=R,c=c,lm=False)
LIGHTS=[] # e,s,z,colour,watts,radius
W1=(1,.74,.48);W2=(1,.80,.57)
for e,s in PEND: LIGHTS.append((e,s,1.50,W1,9,.05))
LIGHTS+=[(-1.75,3.0,2.0,W1,42,.10),(-3.28,4.5,1.0,W1,9,.03),(-1.7,-.35,2.2,W2,34,.13),(.55,-.2,2.2,W2,20,.13),(.75,4.4,1.95,W2,18,.08),(3.85,-1.2,2.2,W2,34,.13),(3.4,3.0,2.2,W1,34,.13),(3.85,-2.7,2.2,(.72,.86,1),30,.13),(3.3,4.25,.7,(1,.3,.34),4,.2),(3.45,4.2,1.5,W1,5,.2),(-.5,3.75,1.5,(.35,.55,1),4,.25)]
