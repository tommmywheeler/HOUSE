import numpy as np,sys,subprocess,os
from PIL import Image
P=48;S=4096;RNG=6.
if len(sys.argv)>1:
    import oidn
    from scipy.ndimage import distance_transform_edt,binary_dilation,gaussian_filter
    y=int(sys.argv[1]);A=np.load('lm.npy',mmap_mode='r');d=oidn.NewDevice();oidn.CommitDevice(d)
    for x in range(0,S,1024):
        y0,x0=max(0,y-P),max(0,x-P);y1,x1=min(S,y+1024+P),min(S,x+1024+P);a=np.array(A[y0:y1,x0:x1],'f');m=~binary_dilation(a.sum(-1)<=2e-5,iterations=2)
        def fill(a):
            if not m.any(): return a
            i=distance_transform_edt(~m,return_distances=False,return_indices=True);o=a[i[0],i[1]].copy()
            for sg in (24,10,4):
                w=gaussian_filter(m.astype('f'),sg);g=np.stack([gaussian_filter(a[...,c]*m,sg) for c in range(3)],-1)/np.maximum(w,1e-6)[...,None];u=(~m)&(w>.02);o[u]=g[u]
            return np.ascontiguousarray(o.astype('f'))
        a=fill(a)
        o=np.zeros_like(a);f=oidn.NewFilter(d,'RTLightmap');oidn.SetSharedFilterImage(f,'color',a,oidn.FORMAT_FLOAT3,a.shape[1],a.shape[0]);oidn.SetSharedFilterImage(f,'output',o,oidn.FORMAT_FLOAT3,a.shape[1],a.shape[0]);oidn.CommitFilter(f);oidn.ExecuteFilter(f);oidn.ReleaseFilter(f)
        o=fill(o);q=o[y-y0:y-y0+1024,x-x0:x-x0+1024];np.save(f'lt_{y}_{x}.npy',(np.sqrt(np.clip(q,0,RNG)/RNG)*255+np.random.default_rng(x+y).uniform(0,1,q.shape[:2])[...,None]).clip(0,255).astype('uint8'))
else:
    for y in range(0,S,1024): subprocess.run([sys.executable,'light.py',str(y)],check=True);print(y,flush=True)
    Image.fromarray(np.vstack([np.hstack([np.load(f'lt_{y}_{x}.npy') for x in range(0,S,1024)]) for y in range(0,S,1024)])[::-1]).save('site/light.jpg',quality=94,subsampling=0)
