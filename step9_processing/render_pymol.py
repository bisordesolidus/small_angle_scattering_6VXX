"""Загрузка подготовленных совмещений в PyMOL. Отдельный Python PyMOL либо run в чистом окне."""
import os, math, json, time
from pathlib import Path
from pymol import cmd

HERE = Path(globals().get("__script__", globals().get("__file__", "render_pymol.py"))).resolve().parent
BASE = Path(os.environ.get("SAXS_RESULTS", str(HERE/"results"))).resolve()
PNG = int(os.environ.get("SAXS_PIXELS", "0"))   # 0 — только сеанс
WIDTH = 222.0                                   # поле квадратного изображения, Å
ANGLES = {"front":(1,0,0, 0,0,-1, 0,1,0),      # с -Y, вверх +Z
          "side": (0,0,1, 1,0,0, 0,1,0),       # с +X, вверх +Z
          "top":  (1,0,0, 0,1,0, 0,0,1)}       # с +Z
CENTER = {"monomer":(17,-15,6), "oligomer":(-2,-2,6)}
# Цвета исходных цепей A, B и C. Реконструкции показаны тёплым тоном.
COLORS = dict(chainA=[0.06,0.28,0.55],chainB=[0.01,0.52,0.46],
              chainC=[0.51,0.22,0.64],envelope6=[0.95,0.58,0.20])
ALPHA = {"DENSS":0.61,"DAMMIN":0.60,"GASBORI":0.62} # доля прозрачности

def place(form,direction):
    distance=WIDTH/(2*math.tan(math.radians(10)))
    v=(*ANGLES[direction],0.,0.,-distance,*CENTER[form],distance-148,distance+148,20.)
    cmd.set_view(v,animate=0)
    return list(cmd.get_view())

def configure():
    if cmd.get_names("all"):
        raise RuntimeError("Откройте отдельное пустое окно PyMOL. Уже загруженные объекты сохранены.")
    cmd.bg_color("white")
    for setting,value in dict(auto_zoom=0,orthoscopic=1,field_of_view=20,depth_cue=0,
            ray_shadows=0,ray_trace_fog=0,ray_opaque_background=1,
            specular=0.20,ambient=0.49,direct=0.52,reflect=0.25,
            cartoon_fancy_helices=1,cartoon_smooth_loops=1,cartoon_sampling=10,
            antialias=1,sphere_quality=2,max_threads=8,
            normalize_ccp4_maps=0,transparency_mode=2,scene_animation_duration=0,
            movie_auto_interpolate=0).items():
        cmd.set(setting,value)
    for col,rgb in COLORS.items():
        cmd.set_color(col,rgb)
    cmd.viewport(820,820)

def atom_model(path,name,ref=False):
    cmd.load(str(path),name,format="pdb",quiet=1)
    cmd.hide("everything",name)
    if ref:
        for ch in "ABC":
            cmd.color("chain"+ch,f"{name} and chain {ch}")
        cmd.show("cartoon",name)
        cmd.set("cartoon_transparency",0,name)
    else:
        cmd.unbond(name,name)
        cmd.color("envelope6",name)
        cmd.show("spheres",name)

def load_result(row):
    p=BASE/"aligned"/row["file"]
    obj=row["id"]
    method=row["method"]
    if method=="DENSS":
        mapname="rho_"+obj
        cmd.load(str(p),mapname,format="ccp4",quiet=1)
        cmd.isosurface(obj,mapname,row["iso"])
        cmd.color("envelope6",obj)
        cmd.set("transparency",ALPHA[method],obj)
        cmd.disable(mapname)
    else:
        atom_model(p,obj)
        if cmd.count_atoms(obj)!=row["n_points"]:
            raise ValueError(f"PyMOL прочитал неполное число точек {obj}")
        radius=1.90 if method=="GASBORI" else (3.60 if row["sym"]=="P3" else 3.90)
        cmd.alter(obj,"vdw="+str(radius))
        cmd.set("sphere_scale",1.,obj)
        cmd.set("sphere_transparency",ALPHA[method],obj)
        cmd.rebuild(obj)
    return obj

def build():
    rows=json.loads((BASE/"transforms.json").read_text(encoding="utf-8"))["models"]
    configure()
    for form in ("monomer","oligomer"):
        atom_model(BASE/"aligned"/(form+".pdb"),"ref_"+form,True)
    if PNG:
        (BASE/"png").mkdir(exist_ok=True)
    views={}
    for i,r in enumerate(rows,1):
        obj=load_result(r)
        cmd.disable("all")
        cmd.enable("ref_"+r["form"])
        cmd.enable(obj)
        print(i,obj,cmd.get_extent(obj),flush=True)
        for label in ANGLES:
            key=f"{i:02d}_{obj}_{label}"
            views[key]=place(r["form"],label)
            cmd.scene(key,"store",quiet=1)
            if PNG:
                cmd.png(str(BASE/"png"/(obj+"_"+label+".png")),width=PNG,height=PNG,ray=1,quiet=1)
    cmd.scene(next(iter(views)),"recall",animate=0)
    cmd.set("scene_buttons",1)
    (BASE/"views.json").write_text(json.dumps(views,indent=2),encoding="utf-8")
    if os.environ.get("SAXS_SESSION","yes")!="no":
        cmd.save(str(BASE/"6VXX.pse"),quiet=1)
    print("Prepared",len(views),"scenes",flush=True)

if __name__ != "render_pymol":
    build()
