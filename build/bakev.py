exec(open('build.py').read())
import pickle
SPP=36;vc=OB['VC'][0];bk=sc.render.bake;bk.use_pass_color=False
for m in BM.values(): m.node_tree.nodes['Principled BSDF'].inputs['Metallic'].default_value=0
ca=vc.data.color_attributes.new(name='L',type='FLOAT_COLOR',domain='POINT');vc.data.color_attributes.active_color=ca
bpy.ops.object.select_all(action='DESELECT');vc.select_set(True);bpy.context.view_layer.objects.active=vc;bk.target='VERTEX_COLORS';sc.cycles.samples=SPP*5
t=time.time();bpy.ops.object.bake(type='DIFFUSE',pass_filter={'DIRECT','INDIRECT'});q=np.zeros(len(vc.data.vertices)*4,'f');ca.data.foreach_get('color',q);print('vbake',time.time()-t,flush=True)
D=pickle.load(open('baked.pkl','rb'));assert len(D['geo']['LM'][0])==len(OB['LM'][1]);D['vc']=q.reshape(-1,4)[:,:3];D['geo']={k:[x for x in o[1:]] for k,o in OB.items()};D['mat']=MAT;pickle.dump(D,open('baked.pkl','wb'));print('DONE')
