# the race line: hand-placed points, relaxed until it clears the furniture and the bends are smooth
import os,pickle,numpy as np
if os.path.exists('/tmp/ob.pkl'):
    from PIL import Image,ImageDraw;from scipy.ndimage import map_coordinates;ob,dist,gxD,gyD,x0,z0,C,W,H=pickle.load(open('/tmp/ob.pkl','rb'))
else: exec(open('track.py').read().split("at=lambda A,p")[0]);pickle.dump((ob,dist,gxD,gyD,x0,z0,C,W,H),open('/tmp/ob.pkl','wb'))
at=lambda A,p:map_coordinates(A,[(p[:,1]-z0)/C-.5,(p[:,0]-x0)/C-.5],order=1,mode='nearest')
from scipy.interpolate import splprep,splev
W_=[(500,335),(430,335),(360,322),(300,275),(240,262),(170,268),(112,290),(92,350),(91,440),(91,540),(92,640),(94,730),(112,800),(150,856),(218,868),(285,866),(335,820),(352,745),(305,680),(302,630),(342,575),(318,522),(250,514),(204,476),(199,415),(201,355),(228,318),(275,325),(305,372),(335,425),(385,447),(425,470),(439,540),(439,700),(440,840),(466,898),(495,865),(479,800),(479,640),(480,500),(515,450),(560,449),(597,490),(598,600),(598,710),(599,800),(640,838),(682,890),(716,950),(761,975),(800,945),(822,895),(862,862),(896,810),(893,735),(858,712),(832,755),(800,790),(766,760),(764,700),(735,655),(692,632),(680,560),(690,490),(735,455),(790,455),(838,425),(836,375),(806,335),(832,290),(842,225),(808,185),(772,215),(762,275),(725,330),(672,378),(620,372),(570,340)]
w=np.array(W_,float)*.01+[x0,z0]
def smp(p,ds=.03):
    q=np.vstack([p,p[:1]]);l=np.r_[0,np.cumsum(np.hypot(*np.diff(q,axis=0).T))];n=int(l[-1]/ds);t=np.linspace(0,l[-1],n,endpoint=False);return np.stack([np.interp(t,l,q[:,i]) for i in (0,1)],1),l[-1]
tck,_=splprep(np.vstack([w,w[:1]]).T,s=.02,per=True);p=np.array(splev(np.linspace(0,1,4000,endpoint=False),tck)).T;p,L=smp(p);a0=p.copy()
for it in range(420):
    n=len(p);l=(np.roll(p,1,0)+np.roll(p,-1,0))/2-p;l2=(np.roll(l,1,0)+np.roll(l,-1,0))/2-l
    m4=(np.roll(p,4,0)+np.roll(p,-4,0))/2-p;R4=np.hypot(*m4.T);tight=np.clip((R4-.018)/.012,0,1)[:,None]   # only unpick bends tighter than about 40 cm
    c=at(dist,p);g=np.stack([at(gxD,p),at(gyD,p)],1);v=.22*l*.5-.16*l2+.07*m4*tight+g*np.clip(.245-c,0,.07)[:,None]*.30
    d=p[:,None]-p[None];r2=np.hypot(d[...,0],d[...,1]);ii=np.abs(np.arange(n)[:,None]-np.arange(n));ii=np.minimum(ii,n-ii);m=(ii>24)&(r2<.48);v+=(d/np.maximum(r2,1e-3)[...,None]*np.clip(.48-r2,0,.05)[...,None]*m[...,None]).sum(1)/np.maximum(m.sum(1),1)[:,None]*.22
    da=a0[None]-p[:,None];j=np.hypot(da[...,0],da[...,1]).argmin(1);v+=(a0[j]-p)*.02
    p=p+v
    if it%30==29:p,L=smp(p)
n=len(p);d=p[:,None]-p[None];r2=np.hypot(d[...,0],d[...,1]);ii=np.abs(np.arange(n)[:,None]-np.arange(n));ii=np.minimum(ii,n-ii);sep=np.where(ii>24,r2,9).min(1);c=at(dist,p);hw=np.minimum(.235,np.minimum(c-.022,sep/2-.014))
t=np.roll(p,-1,0)-np.roll(p,1,0);h=np.arctan2(t[:,1],t[:,0]);k=np.angle(np.exp(1j*(np.roll(h,-3)-np.roll(h,3))))/(6*.03)
print('L %.1f clear %.3f sep %.3f minR %.3f turning %.1f rad'%(L,c.min(),sep.min(),1/np.abs(k).max(),np.abs(np.angle(np.exp(1j*np.diff(h)))).sum()),'half width',np.round(np.percentile(hw,[0,5,25,50]),3));b=np.argsort(hw)[:400:40];print('narrowest at',[tuple(((p[i]-[x0,z0])*100).astype(int)) for i in b])
np.save('track.npy',p);np.save('dist.npy',dist);pickle.dump((x0,z0,C),open('grid.pkl','wb'))
im=Image.fromarray((~ob*200+40).astype('uint8')).convert('RGB').resize((W*2,H*2));dr=ImageDraw.Draw(im);q=[tuple((a-[x0,z0])*100) for a in p]
for (x,y),r in zip(q,np.maximum(hw,.01)*100): dr.ellipse((x-r,y-r,x+r,y+r),fill=(60,60,70))
dr.line(q+q[:1],fill=(255,170,40),width=3);im.save('trk1.png')
