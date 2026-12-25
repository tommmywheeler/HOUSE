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
    gr=g(a*420+o[ids,0],b*1400*.55+o[ids,1]);fi=g(a*900+o[ids,1],b*3300+o[ids,0]);fl=(fi<-1.15)*np.clip((-1.15-fi)*1.4,0,1);gr=gr*.82+fi*.34
    c=lerp(c0,c1,np.clip(.5+gr*.17,0,1)); c=c*(1+var*t[ids])[...,None]; c=c*(1+np.stack([hue[ids]*.018,0*a,-hue[ids]*.03],-1))
    k=0
    if knots:
        kn=np.zeros_like(a); cx=r.uniform(.1,.9,(m,2)); L=r.uniform(.4,.9,m); has=r.random(m)<knots
        d=np.hypot((a-cx[ids,0]*L[ids])*.6,b-.03-cx[ids,1]*.07); kn=np.exp(-(d/.006)**2)*has[ids]+.35*np.exp(-(d/.018)**2)*has[ids]; c=c*(1-.6*np.clip(kn,0,1))[...,None]
    c=c*(1-.2*fl)[...,None];e=np.clip(dist/groove,0,1); c=c*(.35+.65*e)[...,None]
    save(c,name,84); h=np.minimum(dist/.002,1)*1.2+gr*.10-fl*.25; h=h.reshape(S//2,2,S//2,2).mean((1,3)); nrm(h,ns,name+'_n')
# herringbone 2.4 m tile
S=4096; W=.12;n=5
Y,X=(np.mgrid[0:S,0:S]+.5)*2.4/S
i=np.floor(X/W).astype(int); j=np.floor(Y/W).astype(int); fx=X-i*W; fy=Y-j*W
m=(i-j)%(2*n); hz=m<n
i0=np.where(hz,(i-m)%20,i); j0=np.where(hz,j,(j-(2*n-1-m))%20)
a=np.where(hz,m*W+fx,(2*n-1-m)*W+fy); b=np.where(hz,fy,fx)
ids=(i0*20+j0)*2+hz
dist=np.minimum(np.minimum(a,n*W-a),np.minimum(b,W-b))
boards(ids,a,b,dist,(.50,.375,.25),(.75,.61,.445),.055,'herr',2.2,.12)
# oak strip 3.2 m tile, boards along u
Y,X=(np.mgrid[0:S,0:S]+.5)*3.2/S
rows=25; bw=3.2/rows; j=np.floor(Y/bw).astype(int); b=Y-j*bw; ids=np.zeros_like(j); a=np.zeros_like(X); e=np.zeros_like(X); q=0
for r_ in range(rows):
    L=R.uniform(.45,1.1,5); L*=3.2/L.sum(); ed=np.r_[0,np.cumsum(L)]+0; off=R.uniform(0,3.2); M=j==r_; x=(X[M]+off)%3.2; s=np.clip(np.searchsorted(ed,x,'right')-1,0,4)
    ids[M]=q+s; a[M]=x-ed[s]; e[M]=np.minimum(x-ed[s],ed[s+1]-x); q+=5
boards(ids,a,b,np.minimum(e,np.minimum(b,bw-b)),(.43,.27,.145),(.75,.54,.32),.12,'oak',2.2,.6,.0018)
