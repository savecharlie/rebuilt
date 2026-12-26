"""The simulated stacks as woodpiles in snow. Blender Cycles; every log sits where the physics left it.
Builds on ~/iris-the-maker/art/luminarias (same renderer and snow/dirt noise method).
  blender -b --python picture.py -- SAMPLES WIDTH OUT.png RUN RUN RUN     (RUN = runs/NAME.npz, left to right)"""
import bpy, math, random, sys
import numpy as np
from mathutils import noise, Vector
a = sys.argv[sys.argv.index('--') + 1:]; SAM, WID, OUT, RUNS = int(a[0]), int(a[1]), a[2], a[3:]
random.seed(25); bpy.ops.wm.read_factory_settings(use_empty=True); S = bpy.context.scene

def mat(name, col, rough=.85, bump=0, scale=30, stretch=None, col2=None):
    m = bpy.data.materials.new(name); m.use_nodes = True; n = m.node_tree; b = n.nodes['Principled BSDF']
    b.inputs['Base Color'].default_value = (*col, 1); b.inputs['Roughness'].default_value = rough
    if bump:
        c = n.nodes.new('ShaderNodeTexCoord'); g = n.nodes.new('ShaderNodeMapping'); t = n.nodes.new('ShaderNodeTexNoise')
        g.inputs['Scale'].default_value = stretch or (1, 1, 1); t.inputs['Scale'].default_value = scale; t.inputs['Detail'].default_value = 8
        p = n.nodes.new('ShaderNodeBump'); p.inputs['Strength'].default_value = bump; p.inputs['Distance'].default_value = .01
        L = n.links.new; L(c.outputs['Object'], g.inputs[0]); L(g.outputs[0], t.inputs['Vector']); L(t.outputs['Fac'], p.inputs['Height']); L(p.outputs['Normal'], b.inputs['Normal'])
        if col2:
            r = n.nodes.new('ShaderNodeValToRGB'); r.color_ramp.elements[0].color = (*col, 1); r.color_ramp.elements[1].color = (*col2, 1)
            r.color_ramp.elements[0].position = .38; r.color_ramp.elements[1].position = .62
            L(t.outputs['Fac'], r.inputs[0]); L(r.outputs[0], b.inputs['Base Color'])
    return m

def rings():
    m = bpy.data.materials.new('rings'); m.use_nodes = True; n = m.node_tree; b = n.nodes['Principled BSDF']; L = n.links.new
    c = n.nodes.new('ShaderNodeTexCoord'); w = n.nodes.new('ShaderNodeTexWave'); w.wave_type = 'RINGS'; w.rings_direction = 'SPHERICAL'
    w.inputs['Scale'].default_value = 28; w.inputs['Distortion'].default_value = 1.6; w.inputs['Detail'].default_value = 3
    r = n.nodes.new('ShaderNodeValToRGB'); r.color_ramp.elements[0].color = (.42, .24, .11, 1); r.color_ramp.elements[1].color = (.72, .50, .28, 1)
    L(c.outputs['Object'], w.inputs['Vector']); L(w.outputs['Fac'], r.inputs[0]); L(r.outputs[0], b.inputs['Base Color']); b.inputs['Roughness'].default_value = .8
    return m

BARKS = [mat('bark%d' % i, c, .95, .9, 14, (1, .22, 1), d) for i, (c, d) in enumerate([((.10, .06, .04), (.26, .18, .12)), ((.13, .09, .065), (.32, .25, .19)), ((.08, .05, .035), (.20, .13, .085))])]
RING = rings(); SNOW = mat('snow', (.86, .89, .95), .6, .25, 40); POST = mat('post', (.20, .13, .08), .9, .5, 20)

def log(pts, r, ox):
    P = [Vector((ox + p[0] / 100, p[1] / 100, p[2] / 100)) for p in pts]; r = [q / 100 for q in r]
    P[0] += (P[0] - P[1]).normalized() * r[0]; P[-1] += (P[-1] - P[-2]).normalized() * r[-1]
    c = bpy.data.curves.new('log', 'CURVE'); c.dimensions = '3D'; c.bevel_depth = 1; c.bevel_resolution = 7; c.resolution_u = 4
    s = c.splines.new('BEZIER'); s.bezier_points.add(len(P) - 1)
    for i, (q, p) in enumerate(zip(s.bezier_points, P)): q.co = p; q.radius = r[min(i, len(r) - 1)]; q.handle_left_type = q.handle_right_type = 'AUTO'
    c.materials.append(random.choice(BARKS)); o = bpy.data.objects.new('log', c); S.collection.objects.link(o)
    for p, q, rr in ((P[0], P[1], r[0]), (P[-1], P[-2], r[-1])):
        d = (p - q).normalized(); bpy.ops.mesh.primitive_circle_add(vertices=40, radius=rr * .93, fill_type='NGON', location=p + d * .0015)
        e = bpy.context.object; e.rotation_mode = 'QUATERNION'; e.rotation_quaternion = d.to_track_quat('Z', 'Y'); e.data.materials.append(RING)

GAP = 1.02
for k, f in enumerate(RUNS):
    z = np.load(f, allow_pickle=True); ox = (k - (len(RUNS) - 1) / 2) * GAP - .3
    for A, B, r in zip(z['a'], z['b'], z['r']):
        A, B = np.array(A, float), np.array(B, float)
        log([A[0], *((A[1:] + B[:-1]) / 2), B[-1]], list(r), ox)
    for x in (ox - .025, ox + .625):
        for y in (.28, 1.25):
            bpy.ops.mesh.primitive_cylinder_add(radius=.024, depth=1.0, location=(x, y, .38)); bpy.context.object.data.materials.append(POST)

n = 220; v = []; f = []
for j in range(n):
    for i in range(n):
        x, y = (i / (n - 1) - .5) * 16, (j / (n - 1)) * 18 - 5
        near = min(1, max(0, (abs(y - .75) - 1.0)) / 1.2) if abs(x) < 1.9 else 1
        v.append((x, y, -.004 + near * (.05 * noise.noise(Vector((x * .8, y * .8, 1))) + .10 * noise.noise(Vector((x * .25, y * .25, 7))) + .03)))
for j in range(n - 1):
    for i in range(n - 1): k = j * n + i; f.append((k, k + 1, k + n + 1, k + n))
m = bpy.data.meshes.new('snow'); m.from_pydata(v, [], f); m.materials.append(SNOW)
for p in m.polygons: p.use_smooth = True
S.collection.objects.link(bpy.data.objects.new('snow', m))

w = bpy.data.worlds.new('w'); S.world = w; w.use_nodes = True; w.node_tree.nodes['Background'].inputs[0].default_value = (.16, .24, .42, 1); w.node_tree.nodes['Background'].inputs[1].default_value = .4
def area(loc, at, e, col, size):
    l = bpy.data.lights.new('l', 'AREA'); l.energy = e; l.color = col; l.size = size; o = bpy.data.objects.new('l', l); o.location = loc
    o.rotation_euler = (Vector(at) - Vector(loc)).to_track_quat('-Z', 'Y').to_euler(); S.collection.objects.link(o)
area((-3.6, -3.0, 1.5), (0, .3, .3), 300, (1, .58, .27), .35)
area((3.5, -2.0, 3.5), (0, .4, .3), 40, (.55, .7, 1), 2.5)
c = bpy.data.cameras.new('c'); c.lens = 43; o = bpy.data.objects.new('c', c); S.collection.objects.link(o); S.camera = o
o.location = (0, -3.75, 1.38); o.rotation_euler = (Vector((0, .3, .37)) - o.location).to_track_quat('-Z', 'Y').to_euler()
S.render.engine = 'CYCLES'; S.cycles.samples = SAM; S.cycles.use_denoising = True; S.render.threads_mode = 'FIXED'; S.render.threads = 4
S.render.resolution_x = WID; S.render.resolution_y = int(WID * .42); S.view_settings.view_transform = 'AgX'; S.view_settings.exposure = .3
S.render.filepath = OUT; bpy.ops.render.render(write_still=True)
