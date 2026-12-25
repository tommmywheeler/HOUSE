exec(open('build.py').read())
import pickle
S=4096
if 1:
    for k,(e,s,z) in {'envk':(2.7,-.4,1.3),'envl':(-1.6,1.2,1.2)}.items():
        o=cam(e,s,z,e,s-1,z,typ='PANO');o.data.panorama_type='EQUIRECTANGULAR';sc.view_settings.view_transform='Raw';sc.view_settings.exposure=0;sc.render.resolution_x=1024;sc.render.resolution_y=512;sc.cycles.samples=40;sc.cycles.use_denoising=True;sc.render.image_settings.file_format='OPEN_EXR' ;sc.render.filepath=f'/home/claude/h/{k}.exr';bpy.ops.render.render(write_still=True)
        im=bpy.data.images.load(f'/home/claude/h/{k}.exr');q=np.zeros(1024*512*4,'f');im.pixels.foreach_get(q);np.save(k+'.npy',q.reshape(512,1024,4)[::-1,:,:3]);print(k,q.max(),flush=True)

sc.view_settings.view_transform='AgX'
for m in BM.values():
    b=m.node_tree.nodes['Principled BSDF'];b.inputs['Metallic'].default_value=0
    for l in list(b.inputs['Normal'].links): m.node_tree.links.remove(l)
lm=OB['LM'][0];vc=OB['VC'][0];nd=OB['ND']
bpy.context.view_layer.objects.active=lm;lm.select_set(True);lu=lm.data.uv_layers.new(name='LMUV');lm.data.uv_layers.active=lu
bpy.ops.object.mode_set(mode='EDIT');bpy.ops.mesh.select_all(action='SELECT');bpy.ops.uv.smart_project(angle_limit=1.15,island_margin=0,area_weight=0,correct_aspect=False,scale_to_bounds=False);bpy.ops.uv.select_all(action='SELECT');bpy.ops.uv.average_islands_scale();bpy.ops.uv.pack_islands(rotate=False,margin_method='FRACTION',margin=9/S,shape_method='AABB');bpy.ops.object.mode_set(mode='OBJECT')
u=np.zeros(len(lm.data.loops)*2,'f');lm.data.uv_layers['LMUV'].data.foreach_get('uv',u);u=u.reshape(-1,2)
a=u.reshape(-1,3,2);d1=a[:,1]-a[:,0];d2=a[:,2]-a[:,0];ar=np.abs(d1[:,0]*d2[:,1]-d1[:,1]*d2[:,0]).sum()/2;P=OB['LM'][1][OB['LM'][4]];w=np.linalg.norm(np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]),axis=1).sum()/2;print('fill',ar,'m2',w,'px/m',(ar/w)**.5*S,flush=True)
img=bpy.data.images.new('bk',S,S,float_buffer=True,alpha=False)
for ms in lm.data.materials: n=ms.node_tree.nodes.new('ShaderNodeTexImage');n.image=img;ms.node_tree.nodes.active=n
bk=sc.render.bake;bk.use_pass_color=False;bk.margin=4;sc.cycles.samples=22;sc.cycles.use_denoising=False
def act(o): bpy.ops.object.select_all(action='DESELECT');o.select_set(True);bpy.context.view_layer.objects.active=o
act(lm);t=time.time();bpy.ops.object.bake(type='DIFFUSE',pass_filter={'DIRECT','INDIRECT'},uv_layer='LMUV');print('bake',time.time()-t,flush=True)
q=np.zeros(S*S*4,'f');img.pixels.foreach_get(q);np.save('lm.npy',q.reshape(S,S,4)[...,:3]);del q;bpy.data.images.remove(img)
F=nd[4][::14];vi,ix=np.unique(F,return_inverse=True);me=bpy.data.meshes.new('np');Vn=nd[1][vi];me.from_pydata(np.c_[Vn[:,0],-Vn[:,2],Vn[:,1]].tolist(),[],ix.reshape(-1,3).tolist());me.materials.append(BM['needle']);npo=bpy.data.objects.new('np',me);sc.collection.objects.link(npo)
def vb(o,spp):
    m=o.data;ca=m.color_attributes.new(name='L',type='FLOAT_COLOR',domain='POINT');m.color_attributes.active_color=ca;act(o);bk.target='VERTEX_COLORS';sc.cycles.samples=spp;t=time.time();bpy.ops.object.bake(type='DIFFUSE',pass_filter={'DIRECT','INDIRECT'});q=np.zeros(len(m.vertices)*4,'f');ca.data.foreach_get('color',q);print('vb',len(m.vertices),time.time()-t,flush=True);return q.reshape(-1,4)[:,:3].copy()
nl=vb(npo,32);sc.collection.objects.unlink(npo);v=vb(vc,44)
pickle.dump({'u':u,'vc':v,'np':(Vn,nl),'S':S,'geo':{k:[x for x in o[1:]] for k,o in OB.items()},'mat':MAT},open('baked.pkl','wb'));print('DONE')
