import numpy as np, json
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from scipy.ndimage import map_coordinates, gaussian_filter
R=np.random.default_rng(7)
def noise(n,sx,sy,seed=0):
    r=np.random.default_rng(seed); f=np.fft.fft2(r.normal(size=(n,n))); k=np.fft.fftfreq(n)[:,None]; l=np.fft.fftfreq(n)[None]
    a=np.real(np.fft.ifft2(f*np.exp(-2*np.pi**2*((k*sy)**2+(l*sx)**2)))); return (a-a.mean())/a.std()
def save(a,n,q=88): Image.fromarray((np.clip(a,0,1)*255).astype('uint8')).save(f'site/{n}.jpg',quality=q,subsampling=0)
def nrm(h,s,n,q=90):
    dx=(np.roll(h,-1,1)-np.roll(h,1,1))*s; dy=(np.roll(h,-1,0)-np.roll(h,1,0))*s
    v=np.stack([-dx,dy,np.ones_like(h)],-1); v/=np.linalg.norm(v,axis=-1,keepdims=True); save(v*.5+.5,n,q)
# grain: u along the board
N=1024
warp=noise(N,220,40,1)*22
yy,xx=np.mgrid[0:N,0:N].astype(float)
ring=np.sin(2*np.pi*(yy*6/N)+warp*.22+noise(N,120,9,2)*.9)
G=.45*ring+.5*noise(N,70,2.2,3)+.35*noise(N,26,.8,4)+.45*noise(N,200,30,5); G=(G-G.mean())/G.std()
def g(a,b): return map_coordinates(G,[b%N,a%N],order=1,mode='wrap')
def lerp(a,b,t): return np.array(a)*(1-t[...,None])+np.array(b)*t[...,None]
def boards(ids,a,b,dist,c0,c1,var,name,ns,knots=0,groove=.0014):
    r=np.random.default_rng(3); m=ids.max()+1; o=r.uniform(0,N,(m,2)); t=r.normal(size=m); hue=r.normal(size=m)
    gr=g(a*420+o[ids,0],b*1400*.55+o[ids,1])
    c=lerp(c0,c1,np.clip(.5+gr*.17,0,1)); c=c*(1+var*t[ids])[...,None]; c=c*(1+np.stack([hue[ids]*.018,0*a,-hue[ids]*.03],-1))
    k=0
    if knots:
        kn=np.zeros_like(a); cx=r.uniform(.1,.9,(m,2)); L=r.uniform(.4,.9,m); has=r.random(m)<knots
        d=np.hypot((a-cx[ids,0]*L[ids])*.6,b-.03-cx[ids,1]*.07); kn=np.exp(-(d/.006)**2)*has[ids]+.35*np.exp(-(d/.018)**2)*has[ids]; c=c*(1-.6*np.clip(kn,0,1))[...,None]
    e=np.clip(dist/groove,0,1); c=c*(.35+.65*e)[...,None]
    save(c,name); h=np.minimum(dist/.002,1)*1.2+gr*.10; nrm(h,ns,name+'_n')
# plain wood
Y,X=np.mgrid[0:1024,0:1024]/1024.; gr=g(X*1024,Y*1024); save(.5+np.repeat(gr[...,None],3,2)*.055,'grain')
Y,X=np.mgrid[0:512,0:512]/512.;n_=24;u,v=X*n_,Y*n_;ck=(np.floor(u)+np.floor(v))%2;warp_=np.abs(np.sin(np.pi*u));weft=np.abs(np.sin(np.pi*v));h=np.where(ck==0,warp_**.6*(.6+.4*weft),weft**.6*(.6+.4*warp_));nrm(h*3.2,1.,'fab_n')
fur=noise(1024,1.6,7,10)+.8*noise(1024,7,1.6,11)+noise(1024,26,26,12)*.35;nrm(fur,.4,'fur_n');save(.5+np.repeat((fur/fur.std())[...,None],3,2)*.02,'fur')
p=np.abs(((X+Y)*4)%1-.5);q_=np.abs(((X-Y)*4)%1-.5);quilt=np.minimum(.5-p,.5-q_);nrm(gaussian_filter(np.minimum(quilt/.16,1)**.7*7,2.2,mode='wrap'),1.,'quilt_n')
R_=np.abs(np.sin(np.pi*Y*16))**.8;row=np.floor(Y*16);br=np.abs(np.sin(np.pi*(X*20+np.where(row%2==0,1,-1)*((Y*16)%1)*.9)))**.7;jh=R_*(.45+.55*br);nrm(jh*5,1.,'jute_n');k_=(.74+.26*jh)[...,None];save(np.array([.70,.565,.375])*k_,'jute')
nrm(noise(1024,5,5,41)*.9+noise(1024,14,14,42)*1.4,.5,'plas_n');nrm(noise(512,60,.7,43),.7,'brush_n')
nrm(gaussian_filter(np.abs(np.sin(np.pi*Y*16))**.7*6,1.2,mode='wrap'),1.,'rib_n')
q=.5+noise(1024,40,60,20)*.5; v=np.exp(-np.abs(noise(1024,60,60,21)+noise(1024,12,12,22)*.25)*26); qz=np.stack([.86-.10*v,.845-.11*v,.82-.12*v],-1)+noise(1024,30,30,23)[...,None]*.008; save(qz,'quartz')
# silver star cloth
im=Image.new('RGB',(1024,1024),(158,158,166)); d=ImageDraw.Draw(im); r=np.random.default_rng(5)
for _ in range(330):
    x,y=r.uniform(20,1004,2); s=r.choice([4,6,9,13]); an=r.uniform(0,6); pts=[(x+np.cos(an+k*np.pi/5)*s*(1 if k%2==0 else .42),y+np.sin(an+k*np.pi/5)*s*(1 if k%2==0 else .42)) for k in range(10)]; d.polygon(pts,fill=(232,232,238))
im.save('site/stars.jpg',quality=90)
# wall map from Natural Earth outlines
W,H=4096,2117; topo=json.load(open('wa/package/countries-50m.json')); sc,tr=topo['transform']['scale'],topo['transform']['translate']
arcs=[np.cumsum(np.array(x),0)*sc+tr for x in topo['arcs']]
def ringp(r): return np.vstack([arcs[k] if k>=0 else arcs[~k][::-1] for k in r])
lon0,lon1,lat0,lat1=-170,190,-56,76.2
mer=lambda l:np.log(np.tan(np.pi/4+np.radians(np.clip(l,-84,84))/2)); m0,m1=mer(lat0),mer(lat1)
base=np.zeros((H,W,3)); w=noise(2048,60,60,31)+noise(2048,30,30,32)*.3; w=np.array(Image.fromarray(w.astype('f')).resize((W,H)))
base[:]=lerp((.125,.125,.235),(.20,.20,.335),np.clip(.4+w*.16,0,1)); im=Image.fromarray((base*255).astype('uint8')); d=ImageDraw.Draw(im)
cols=[(226,190,172),(196,184,170),(233,205,186),(214,176,158),(206,196,186)]
P=lambda p:[(float((x-lon0)/(lon1-lon0)*W),float((m1-mer(y))/(m1-m0)*H)) for x,y in p]
lab=[]
for n_,ge in enumerate(topo['objects']['countries']['geometries']):
    if ge.get('type') is None or ge['properties']['name']=='Antarctica': continue
    big=(0,None)
    for poly in ([ge['arcs']] if ge['type']=='Polygon' else ge['arcs']):
        p=ringp(poly[0])
        if np.ptp(p[:,0])>300: p[:,0]=np.where(p[:,0]<0,p[:,0]+360,p[:,0])
        q=P(p); d.polygon(q,fill=cols[(n_*7)%5],outline=(120,96,100)); 
        A=np.ptp([x for x,_ in q])*np.ptp([y for _,y in q])
        if A>big[0]: big=(A,q)
    if big[0]>2600: lab.append((big,ge['properties']['name']))
import glob
fp=[f for f in glob.glob('/usr/share/fonts/**/*.ttf',recursive=True) if 'Sans-Bold.ttf' in f or 'Sans-Regular' in f]; print(fp[:3])
for (A,q),t in lab:
    q=np.array(q); s=int(np.clip(A**.5*.07,15,58)); f=ImageFont.truetype(fp[0],s) if fp else ImageFont.load_default(s); d.text(tuple((q.min(0)+q.max(0))/2),t.upper(),fill=(52,48,72),font=f,anchor='mm')
im.save('site/map.jpg',quality=86)
# simple original pictures, 4x2 atlas
at=Image.new('RGB',(2048,1024)); 
def sea(seed,sky,water,hor=.45):
    r=noise(512,60,4,seed); y=np.mgrid[0:512,0:512][0]/512.; c=np.where((y<hor)[...,None],lerp(sky,(.95,.93,.9),np.clip(y/hor*.6+noise(512,50,12,seed+1)*.12,0,1)),lerp(water,(.75,.87,.88),np.clip(.25+r*.2,0,1))); return Image.fromarray((np.clip(c,0,1)*255).astype('uint8'))
ims=[sea(40,(.45,.65,.8),(.1,.35,.45)),sea(50,(.75,.7,.75),(.2,.45,.42),.6),sea(60,(.12,.13,.25),(.1,.1,.18),.7),sea(70,(.5,.75,.85),(.45,.5,.25),.55)]
b=Image.new('RGB',(512,512),(122,168,178)); d=ImageDraw.Draw(b); r=np.random.default_rng(4)
def br(x,y,an,l,w):
    if l<14: return
    x2,y2=x+np.cos(an)*l,y+np.sin(an)*l; d.line((x,y,x2,y2),fill=(92,82,62),width=max(1,int(w)))
    if l<60:
        for _ in range(3):
            c=r.normal(size=2)*9; s=r.uniform(4,8); d.ellipse((x2+c[0]-s,y2+c[1]-s,x2+c[0]+s,y2+c[1]+s),fill=(236,226,196))
    for k in (-.5,.42): br(x2,y2,an+k+r.normal()*.2,l*r.uniform(.68,.82),w*.65)
br(60,512,-1.1,120,11); br(300,512,-1.9,100,8); ims.append(b)
o=Image.new('RGB',(512,512),(58,140,150)); d=ImageDraw.Draw(o)
for k in range(90):
    an=r.uniform(-3.0,-.14); l=r.uniform(90,220); c=[(226,84,40),(244,190,60),(200,48,40),(240,130,50)][k%4]; d.line((256,300,256+np.cos(an)*l,300+np.sin(an)*l*.9),fill=c,width=9)
ims.append(o); ims+= [sea(80,(.85,.6,.42),(.5,.3,.3),.6),Image.new('RGB',(512,512),(206,140,88))]
for k,x in enumerate(ims): at.paste(x,((k%4)*512,(k//4)*512))
at.save('site/art.jpg',quality=88)
