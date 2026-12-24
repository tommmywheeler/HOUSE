exec(open('build.py').read())
import pickle
S=int(sys.argv[1]);SPP=int(sys.argv[2])
lm=OB['LM'][0];vc=OB['VC'][0]
bpy.context.view_layer.objects.active=lm;lm.select_set(True)
lu=lm.data.uv_layers.new(name='LMUV');lm.data.uv_layers.active=lu
t=time.time();bpy.ops.object.mode_set(mode='EDIT');bpy.ops.mesh.select_all(action='SELECT')
# merge-free smart unwrap: weld is by shared vertices already
bpy.ops.uv.smart_project(angle_limit=1.15,island_margin=0,area_weight=0,correct_aspect=False,scale_to_bounds=False);bpy.ops.uv.select_all(action='SELECT');bpy.ops.uv.average_islands_scale();bpy.ops.uv.pack_islands(rotate=False,margin_method='FRACTION',margin=2.2/S*1.0,shape_method='AABB');bpy.ops.object.mode_set(mode='OBJECT');print('uv',time.time()-t,flush=True)
nl=len(lm.data.loops);u=np.zeros(nl*2,'f');lm.data.uv_layers['LMUV'].data.foreach_get('uv',u);u=u.reshape(-1,2)
a=u.reshape(-1,3,2);d1=a[:,1]-a[:,0];d2=a[:,2]-a[:,0];ar=np.abs(d1[:,0]*d2[:,1]-d1[:,1]*d2[:,0]).sum()/2;P=OB['LM'][1][OB['LM'][4]];w=np.linalg.norm(np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]),axis=1).sum()/2;print('fill',ar,'m2',w,'px/m',(ar/w)**.5*S,u.min(),u.max(),flush=True)
if len(sys.argv)>3: # reflection panoramas
    for k,(e,s,z) in {'envk':(2.7,-.4,1.3),'envl':(-1.6,1.2,1.2)}.items():
        o=cam(e,s,z,e,s-1,z,typ='PANO');o.data.panorama_type='EQUIRECTANGULAR';sc.view_settings.view_transform='Raw';sc.view_settings.exposure=0;sc.render.resolution_x=1024;sc.render.resolution_y=512;sc.cycles.samples=40;sc.cycles.use_denoising=True;sc.render.image_settings.file_format='OPEN_EXR' ;sc.render.filepath=f'/home/claude/h/{k}.exr';bpy.ops.render.render(write_still=True)
        im=bpy.data.images.load(f'/home/claude/h/{k}.exr');q=np.zeros(1024*512*4,'f');im.pixels.foreach_get(q);np.save(k+'.npy',q.reshape(512,1024,4)[::-1,:,:3]);print(k,q.max(),flush=True)
for m in BM.values(): m.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=0
img=bpy.data.images.new('bk',S,S,float_buffer=True,alpha=False)
for ms in lm.data.materials: n=ms.node_tree.nodes.new('ShaderNodeTexImage');n.image=img;ms.node_tree.nodes.active=n
bk=sc.render.bake;bk.use_pass_color=False;bk.use_pass_direct=True;bk.use_pass_indirect=True;bk.margin=3;sc.cycles.samples=SPP;sc.cycles.use_denoising=False
bpy.ops.object.select_all(action='DESELECT');lm.select_set(True);bpy.context.view_layer.objects.active=lm
t=time.time();bpy.ops.object.bake(type='DIFFUSE',pass_filter={'DIRECT','INDIRECT'},uv_layer='LMUV');print('bake',time.time()-t,flush=True)
q=np.zeros(S*S*4,'f');img.pixels.foreach_get(q);np.save('lm.npy',q.reshape(S,S,4)[...,:3])
ca=vc.data.color_attributes.new(name='L',type='FLOAT_COLOR',domain='POINT');vc.data.color_attributes.active_color=ca
bpy.ops.object.select_all(action='DESELECT');vc.select_set(True);bpy.context.view_layer.objects.active=vc;bk.target='VERTEX_COLORS';sc.cycles.samples=SPP*5
t=time.time();bpy.ops.object.bake(type='DIFFUSE',pass_filter={'DIRECT','INDIRECT'});q=np.zeros(len(vc.data.vertices)*4,'f');ca.data.foreach_get('color',q);print('vbake',time.time()-t,flush=True)
pickle.dump({'u':u,'vc':q.reshape(-1,4)[:,:3],'S':S,'geo':{k:[x for x in o[1:]] for k,o in OB.items()},'mat':MAT},open('baked.pkl','wb'));print('DONE')
