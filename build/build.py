import sys,time,numpy as np; import bpy
exec(open('scene.py').read())
SRGB=lambda h:[((v/12.92) if v<=.04045 else ((v+.055)/1.055)**2.4) for v in [int(h[i:i+2],16)/255 for i in (1,3,5)]]
bpy.ops.wm.read_factory_settings(use_empty=True); sc=bpy.context.scene
def bmat(n,d):
    m=bpy.data.materials.new(n);m.use_nodes=True;nt=m.node_tree;b=nt.nodes['Principled BSDF'];b.inputs['Base Color'].default_value=(*SRGB(d['col']),1);b.inputs['Roughness'].default_value=d['rough'];b.inputs['Metallic'].default_value=d['metal']
    if d['tex']:
        t=nt.nodes.new('ShaderNodeTexImage');t.image=bpy.data.images.load(f'/home/claude/h/site/{d["tex"]}.jpg',check_existing=True);mx=nt.nodes.new('ShaderNodeMix');mx.data_type='RGBA';mx.blend_type='MULTIPLY';mx.inputs[0].default_value=1;mx.inputs[6].default_value=(*[c*(2.2 if d['tex'] in('grain','fur') else 1) for c in SRGB(d['col'])],1);u=nt.nodes.new('ShaderNodeUVMap');u.uv_map='UV';nt.links.new(u.outputs[0],t.inputs[0]);nt.links.new(t.outputs[0],mx.inputs[7]);nt.links.new(mx.outputs[2],b.inputs['Base Color'])
    if d['nrm']:
        t=nt.nodes.new('ShaderNodeTexImage');t.image=bpy.data.images.load(f'/home/claude/h/site/{d["nrm"]}.jpg',check_existing=True);t.image.colorspace_settings.name='Non-Color';q=nt.nodes.new('ShaderNodeNormalMap');q.uv_map='UV';q.inputs[0].default_value=d['ns'];u=nt.nodes.new('ShaderNodeUVMap');u.uv_map='UV';nt.links.new(u.outputs[0],t.inputs[0]);nt.links.new(t.outputs[0],q.inputs[1]);nt.links.new(q.outputs[0],b.inputs['Normal'])
    if d['kind']=='emit': (nt.links.new(mx.outputs[2],b.inputs['Emission Color']) if d['tex'] else setattr(b.inputs['Emission Color'],'default_value',(*SRGB(d['col']),1)));b.inputs['Emission Strength'].default_value=d['emit']
    if d['kind']=='glass': b.inputs['Transmission Weight'].default_value=1;b.inputs['IOR'].default_value=1.1
    return m
BM={n:bmat(n,d) for n,d in MAT.items()}
def mkobj(name,keys):
    V=[];N=[];U=[];F=[];MI=[];k0=0;slots=[]
    for (m,lm) in keys:
        slots.append(m)
        for v,n,u,f in OUT[(m,lm)]: V.append(v);N.append(n);U.append(u);F.append(f+k0);MI+= [len(slots)-1]*len(f);k0+=len(v)
    V,N,U,F=map(np.vstack,(V,N,U,F));me=bpy.data.meshes.new(name)
    # final (x,y,z) y-up -> blender (x,-z,y)
    bv=np.c_[V[:,0],-V[:,2],V[:,1]];bn=np.c_[N[:,0],-N[:,2],N[:,1]]
    me.vertices.add(len(bv));me.vertices.foreach_set('co',bv.ravel().astype('f'));me.loops.add(F.size);me.loops.foreach_set('vertex_index',F.ravel().astype('i'));me.polygons.add(len(F));me.polygons.foreach_set('loop_start',np.arange(0,F.size,3).astype('i'));me.update(calc_edges=True)
    me.polygons.foreach_set('material_index',np.array(MI,'i'));me.polygons.foreach_set('use_smooth',np.ones(len(F),bool))
    l=me.uv_layers.new(name='UV');l.data.foreach_set('uv',U[F.ravel()].ravel().astype('f'));me.normals_split_custom_set_from_vertices(bn)
    for m in slots: me.materials.append(BM[m])
    o=bpy.data.objects.new(name,me);sc.collection.objects.link(o);return o,V,N,U,F,np.array(MI),slots
NOB={'cglass'}
EM=[k for k in OUT if MAT[k[0]]['kind']=='emit'];GL=[k for k in OUT if k[0] in NOB]
LMk=sorted(k for k in OUT if k[1] and k not in EM and k not in GL);VCk=sorted(k for k in OUT if not k[1] and k not in EM and k not in GL and k[0]!='needle')
OB={'LM':mkobj('LM',LMk),'VC':mkobj('VC',VCk),'EM':mkobj('EM',EM),'GL':mkobj('GL',GL),'ND':mkobj('ND',[('needle',False)])}
for k,o in OB.items(): print(k,'verts',len(o[1]),'tris',len(o[4]))
OB['GL'][0].visible_shadow=False;OB['GL'][0].visible_diffuse=False;OB['EM'][0].visible_shadow=False;OB['EM'][0].visible_diffuse=False
for e,s,z,c,w,rad in LIGHTS:
    l=bpy.data.lights.new('l','POINT');l.energy=w;l.color=c;l.shadow_soft_size=rad;o=bpy.data.objects.new('l',l);o.location=(e*K,-s*K,z);sc.collection.objects.link(o);o.visible_camera=False;o.visible_glossy=False
wd=bpy.data.worlds.new('w');sc.world=wd;wd.use_nodes=True;wd.node_tree.nodes['Background'].inputs[0].default_value=(.012,.018,.04,1)
sc.render.engine='CYCLES';sc.cycles.device='CPU';sc.cycles.max_bounces=6;sc.cycles.diffuse_bounces=5;sc.cycles.caustics_reflective=False;sc.cycles.caustics_refractive=False;sc.cycles.sample_clamp_indirect=4
sc.view_settings.view_transform='AgX';sc.view_settings.exposure=.6
def cam(e,s,z,te,ts,tz,f=20,typ='PERSP'):
    c=bpy.data.cameras.new('c');c.type=typ;c.lens=f;c.clip_start=.02;o=bpy.data.objects.new('c',c);sc.collection.objects.link(o);o.location=(e*K,-s*K,z)
    from mathutils import Vector
    o.rotation_euler=(Vector((te*K,-ts*K,tz))-o.location).to_track_quat('-Z','Y').to_euler();sc.camera=o;return o
def shoot(fn,w=800,h=600,spp=32):
    sc.render.resolution_x=w;sc.render.resolution_y=h;sc.cycles.samples=spp;sc.cycles.use_denoising=True;sc.render.filepath=fn;sc.render.image_settings.file_format='JPEG' ;t=time.time();bpy.ops.render.render(write_still=True);print(fn,round(time.time()-t,1),flush=True)
