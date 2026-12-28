"""Blender background renderer. Inputs are deposited coordinates prepared by render_structures.py."""
import bpy, json, math, sys
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view
from pathlib import Path
import numpy as np
args=sys.argv[sys.argv.index('--')+1:]
jobs=json.loads(Path(args[0]).read_text()); out=Path(args[1]);out.mkdir(parents=True,exist_ok=True)
def rgb(h):
    h=h.lstrip('#'); c=[int(h[i:i+2],16)/255 for i in (0,2,4)]
    return tuple(v/12.92 if v<.04045 else ((v+.055)/1.055)**2.4 for v in c)
def material(name,col,metal=0):
    m=bpy.data.materials.new(name);m.diffuse_color=(*rgb(col),1);m.use_nodes=True
    p=m.node_tree.nodes.get('Principled BSDF');p.inputs['Base Color'].default_value=m.diffuse_color
    p.inputs['Roughness'].default_value=.36;p.inputs['Metallic'].default_value=metal
    return m
def reset():
    bpy.ops.object.select_all(action='SELECT');bpy.ops.object.delete(use_global=False)
def sphere(x,r,mat):
    bpy.ops.mesh.primitive_uv_sphere_add(segments=24,ring_count=12,radius=r,location=x)
    o=bpy.context.object;o.data.materials.append(mat)
    for p in o.data.polygons:p.use_smooth=True
def cylinder(a,b,r,mat):
    a=Vector(a);b=Vector(b);v=b-a
    if v.length<1e-6:return
    bpy.ops.mesh.primitive_cylinder_add(vertices=16,radius=r,depth=v.length,location=(a+b)/2)
    o=bpy.context.object;o.rotation_euler=v.to_track_quat('Z','Y').to_euler();o.data.materials.append(mat)
    for p in o.data.polygons:p.use_smooth=True
def unit(x):
    return x/max(np.linalg.norm(x),1e-12)
def setup_camera(center,direction,right,scale,aspect):
    scene=bpy.context.scene
    bpy.ops.object.camera_add(location=Vector(center+direction*300))
    cam=bpy.context.object
    # Camera local X follows the chosen horizontal axis.
    up=unit(np.cross(direction,right))
    from mathutils import Matrix
    rot=Matrix(np.column_stack((right,up,direction)).tolist()).to_quaternion()
    cam.rotation_euler=rot.to_euler();cam.data.type='ORTHO';cam.data.ortho_scale=scale
    scene.camera=cam
    return cam
def area(loc,power,size,target):
    bpy.ops.object.light_add(type='AREA',location=loc)
    o=bpy.context.object;o.data.energy=power;o.data.shape='DISK';o.data.size=size
    o.rotation_euler=(Vector(target)-o.location).to_track_quat('-Z','Y').to_euler()
for job in jobs:
  for view in ['context']:
    reset()
    mats=[material('Loop','#C7B0DD'),material('Helix','#A477C8'),material('Sheet','#7953A1')]
    elems={k:material(k,c,.25 if k in ('FE','ZN') else 0) for k,c in
           {'C':'#7440A0','N':'#34306F','O':'#B33776','S':'#E4B92F','FE':'#B77B13','ZN':'#F3CC37','P':'#A46618'}.items()}
    distance=material('Distance guide','#40374D')
    # Draw the full deposited chain in the overview. Atom close-ups are
    # produced as vectors by structure_sites.py.
    if view=='context':
      for m in job['ribbons']:
        mesh=bpy.data.meshes.new('Deposited C-alpha ribbon');mesh.from_pydata(m['verts'],[],m['faces']);mesh.update()
        ob=bpy.data.objects.new('Chain '+job['chain'],mesh);bpy.context.collection.objects.link(ob)
        for mat in mats:mesh.materials.append(mat)
        for p,idx in zip(mesh.polygons,m['mats']):p.material_index=idx;p.use_smooth=True
    target=job['targets'];lig=job['ligand']
    # Bonds are drawn only within each deposited target residue using covalent radii.
    radii={'C':.76,'N':.71,'O':.66,'S':1.05,'P':1.07}
    for i,a in enumerate(target):
      sphere(a['xyz'],.25,elems.get(a['element'],elems['C']))
      for b in target[:i]:
        if a['res']!=b['res']:continue
        d=np.linalg.norm(np.array(a['xyz'])-b['xyz'])
        if .6<d<radii.get(a['element'],.7)+radii.get(b['element'],.7)+.40:
          
          mid=(np.array(a['xyz'])+np.array(b['xyz']))/2
          cylinder(a['xyz'],mid,.15,elems.get(a['element'],elems['C']))
          cylinder(mid,b['xyz'],.15,elems.get(b['element'],elems['C']))
    # Show deposited cofactor atoms. Connect only short Fe–S pairs in Fe–S clusters.
    for i,a in enumerate(lig):
      sphere(a['xyz'],.62 if a['element'] in ('FE','ZN') else .43,elems.get(a['element'],elems['C']))
      for b in lig[:i]:
        if {a['element'],b['element']}=={'FE','S'} and np.linalg.norm(np.array(a['xyz'])-b['xyz'])<2.8:
          cylinder(a['xyz'],b['xyz'],.13,elems['S'])
    ca=np.array(job['ca']); local=np.array([a['xyz'] for a in target+lig])
    direction0=unit(sum((np.array(l['end'])-l['start'] for l in job['links']),np.zeros(3)))
    pts=ca if view=='context' else local
    centered=pts-pts.mean(axis=0)
    _,_,v=np.linalg.svd(centered,full_matrices=False)
    right0=v[0]
    direction=unit(np.cross(direction0,right0))
    if np.linalg.norm(direction)<.5:direction=unit(np.cross(direction0,[0,0,1]))
    right=unit(np.cross(unit(np.cross(direction,right0)),direction))
    up=unit(np.cross(direction,right))
    # Fit the projected bounding box. Include the highlighted atoms in the overview.
    fit=np.vstack((pts,local))
    coords=np.column_stack((fit@right,fit@up))
    mid=(coords.min(axis=0)+coords.max(axis=0))/2
    center=right*mid[0]+up*mid[1]+direction*float(np.mean(fit@direction))
    width,height=1600,1216
    span=coords.max(axis=0)-coords.min(axis=0)
    scale=max(span[0],span[1]*width/height)*1.20+1.5
    cam=setup_camera(center,direction,right,scale,width/height)
    scene=bpy.context.scene
    scene.render.engine='CYCLES';scene.cycles.samples=48;scene.cycles.use_denoising=False
    scene.render.resolution_x=width;scene.render.resolution_y=height;scene.render.resolution_percentage=100
    scene.render.image_settings.file_format='PNG';scene.render.film_transparent=True
    scene.view_settings.view_transform='Standard'
    scene.world.color=(.8,.8,.8)
    # Large soft sources relative to molecular dimensions.
    light_scale=max(10,scale)
    area(center+direction*light_scale+up*light_scale*.8-right*light_scale*.5,light_scale**2*5.1,light_scale*.9,center)
    area(center+direction*light_scale*.4-right*light_scale,light_scale**2*2.4,light_scale*.8,center)
    area(center-direction*light_scale*.4+up*light_scale,light_scale**2*3.4,light_scale*.7,center)
    bpy.context.view_layer.update()
    projections=[]
    for link in job['links']:
      p=world_to_camera_view(scene,cam,Vector(link['start']))
      q=world_to_camera_view(scene,cam,Vector(link['end']))
      projections.append(dict(res=link['res'],atom=link['atom'],metal=link['metal'],distance=link['distance'],
                              start=[p.x,1-p.y],end=[q.x,1-q.y]))
    scene.render.filepath=str(out/(job['pdb']+'_'+view+'.png'))
    bpy.ops.render.render(write_still=True)
    (out/(job['pdb']+'_'+view+'.json')).write_text(json.dumps(projections,indent=2))
    print('[RENDERED]',job['pdb'],view,flush=True)
