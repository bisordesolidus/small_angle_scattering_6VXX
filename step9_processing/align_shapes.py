"""Регистрация реконструкций МУР в системе координат исходных PDB.
Запуск обычным Python с numpy и scipy. Исходная папка читается без изменений.
"""
from pathlib import Path
import argparse, csv, hashlib, itertools, json, os, re, shutil
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
ROOT = Path(r"D:/БиоФизика/биофизика 7 семестр/рентген/6VXX")
SIGMA = 8.0                 # Å, сглаживание для сравнения формы
MASS = 0.85                 # доля положительной плотности для изоповерхности
DX = 2.0                    # Å, сетка метрики
N = 151                     # центр сетки совпадает с центром Cα
REFLECT = np.diag([-1., 1., 1.])
SEED = 614
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def points(p):
    rows = [s for s in p.read_text(encoding="ascii",errors="replace").splitlines()
            if s.startswith(("ATOM  ","HETATM")) and s[12:16].strip()=="CA"
            and s[16] in (" ", "A") and s[17:20].strip() not in ("WAT","HOH")]
    if not rows:
        raise ValueError(f"Нет координат CA в {p}")
    return np.array([[float(s[j:j+8]) for j in (30,38,46)] for s in rows])

def mrc(path):
    # Денсс пишет оси 1,2,3. В файле быстрее всего меняется x.
    h = np.fromfile(path,dtype="<i4",count=256)
    fl = h.view("<f4")
    if h[3]!=2 or tuple(h[16:19])!=(1,2,3) or not np.allclose(fl[13:16],90):
        raise ValueError(f"Ожидалась ортогональная карта DENSS float32 XYZ: {path}")
    step = fl[10:13]/h[7:10]
    org = fl[49:52].astype(float)
    if np.allclose(org,0):
        org = step*h[4:7]
    cube = np.fromfile(path,dtype="<f4",offset=1024+int(h[23])).reshape(tuple(h[0:3][::-1])).T
    if not np.isfinite(cube).all() or cube.max()<=0:
        raise ValueError(path)
    return cube,step,org

def write_mrc(path,a,sp,start):
    h = np.zeros(256,dtype="<i4")
    fl = h.view("<f4")
    h[:3]=a.shape
    h[3]=2
    h[4:7]=start
    h[7:10]=a.shape
    fl[10:13]=sp*np.array(a.shape)
    fl[13:16]=90.
    h[16:19]=[1,2,3]
    fl[19:22]=[a.min(),a.max(),a.mean()]
    h[22]=1
    h[52]=int.from_bytes(b"MAP ","little")
    h[53]=0x4144
    fl[54]=a.std()
    with path.open("wb") as f:
        h.tofile(f)
        a.T.astype("<f4").tofile(f)

def density_points(path):
    a,d,o=mrc(path)
    # Исключаем слабый фон за пределами маски DENSS только при подгонке.
    mask,md,mo=mrc(path.with_name(path.stem+"_support.mrc"))
    if mask.shape!=a.shape or not np.allclose(md,d) or not np.allclose(mo,o):
        raise ValueError(f"Маска и карта на разных сетках: {path}")
    idx=np.argwhere((mask>0) & (a>0))
    return idx*d+o,a[tuple(idx.T)].astype(float)

def map_in_reference(path,dst,A,t,center):
    # Пересчёт карты с обратным преобразованием на узлы сетки PDB, без изменения масштаба.
    a,d,o=mrc(path)
    sp=2.5
    start=np.rint(center/sp).astype(int)-56
    mat=A.T*sp/d[:,None]
    offset=(A.T@(start*sp-t)-o)/d
    arr=ndi.affine_transform(a,mat,offset,output_shape=(113,)*3,order=3,mode="constant")
    # Отрицательные значения сохранены. Порог задаётся только для отображения.
    w=np.sort(arr[arr>0].astype(float))[::-1]
    level=w[np.searchsorted(np.cumsum(w),MASS*w.sum())]
    write_mrc(dst,arr,sp,start)
    b,d2,o2=mrc(dst)
    assert np.allclose(d2,sp) and np.allclose(o2,start*sp) and np.array_equal(b,arr)
    return float(level),float(arr.sum(dtype=float)*sp**3/(a.sum(dtype=float)*d.prod()))

def save_beads(path,x):
    # Уникальные номера нужны для импорта совпадающих имён CA в PyMOL.
    with path.open("w",encoding="ascii") as fp:
        fp.write("REMARK  Dummy points only. Indices do not identify sequence positions.\n")
        for i,(u,v,w) in enumerate(x,1):
            fp.write(f"ATOM  {i:5d}  CA  GLY D{i:4d}    {u:8.3f}{v:8.3f}{w:8.3f}  1.00  0.00           C  \n")
        fp.write("END\n")
    assert np.max(abs(points(path)-x))<0.00051

def grid(x,w,sig):
    u=x/DX+N//2
    lo=np.floor(u).astype(int)
    a=np.zeros((N,)*3)
    for bits in itertools.product((0,1),repeat=3):
        at=lo+bits
        ok=((at>=0)&(at<N)).all(1)
        vals=w*np.prod(np.where(bits,u-lo,1-u+lo),axis=1)
        np.add.at(a,tuple(at[ok].T),vals[ok])
    if a.sum()<.9999*w.sum():
        raise ValueError("Недостаточная сетка сравнения")
    return ndi.gaussian_filter(a,sig/DX)

def axes(x,w):
    return np.linalg.eigh((x.T*w)@x)[1]

def ref_fields(y):
    w=np.ones(len(y))/len(y)
    f=grid(y,w,SIGMA*np.sqrt(2))
    f*=100/f.max()
    return f,np.array(np.gradient(f,DX)),grid(y,w,SIGMA)

def search(x,w,y,fields,hand):
    # Знак определителя фиксируется отдельно. Углы для оптимизации не ограничены.
    f,grad,_=fields
    flip=np.eye(3) if hand==1 else REFLECT
    U=axes(x,w)
    V=axes(y,np.ones(len(y))/len(y))
    trials=[]
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1,1),repeat=3):
            a=V[:,perm]@np.diag(signs)@U.T
            if np.linalg.det(a)*hand>0:
                trials.append(a)
    for r in Rotation.random(512,random_state=SEED).as_matrix():
        trials.append(r@flip)
    def sample(field,ix):
        return ndi.map_coordinates(field,ix,order=1,prefilter=False,mode='constant')
    def score(a):
        return np.dot(w,sample(f,(a@x.T)/DX+N//2))
    starts=[]
    for idx in np.argsort([score(a) for a in trials])[::-1]:
        a=trials[idx]
        if all(np.trace(a@b.T)<2.78 for b in starts):
            starts.append(a)
        if len(starts)==10:
            break
    def loss(p,base):
        v=p[:3]
        r=Rotation.from_rotvec(v).as_matrix()
        z=(r@base)@x.T
        ix=(z+30*p[3:,None])/DX+N//2
        value=np.dot(w,sample(f,ix))
        g=np.array([sample(der,ix) for der in grad])*w
        angle=np.linalg.norm(v)
        cross=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
        J=np.eye(3)
        if angle>1e-7:
            J+=(1-np.cos(angle))/angle**2*cross+(angle-np.sin(angle))/angle**3*(cross@cross)
        dr=J.T@np.cross(z.T,g.T).sum(0)
        return -value,-np.r_[dr,30*g.sum(1)]
    results=[]
    for a in starts:
        fit=minimize(loss,np.zeros(6),args=(a,),jac=True,method="L-BFGS-B",
                     options={'ftol':1e-9,'maxiter':55,'maxls':9})
        results.append((-fit.fun,Rotation.from_rotvec(fit.x[:3]).as_matrix()@a,fit.x[3:]*30))
    _,A,delta=max(results,key=lambda item:item[0])
    z=x@A.T+delta
    g=grid(z,w,SIGMA)
    ref=fields[2]
    cc=np.vdot(ref,g)/np.sqrt(np.vdot(ref,ref)*np.vdot(g,g))
    return float(cc),A,delta

def classify(p,vol):
    form,group=p.relative_to(vol).parts[:2]
    key=form[0]+group[1]
    notes=[]
    meta={}
    if p.suffix==".mrc":
        method="DENSS"
        log=p.with_suffix(".log").read_text(encoding="utf-8",errors="replace")
        if "FINISHED DENSITY REFINEMENT" not in log:
            raise ValueError(f"Нет отметки завершения DENSS {p}")
        n=int(re.search(r"NCS:\s*(\d+)",log)[1])
        end=int(re.search(r"Number of steps:\s*(\d+)",log)[1])
        raw=re.search(r"NCS Steps:\s*\[([^\]]*)\]",log)[1]
        steps=list(map(int,re.findall(r"\d+",raw)))
        kind=re.search(r"NCS Type:\s*(\w+)",log)[1]
        reached=[s for s in steps if s+1<end]
        meta=dict(ncs=n,kind=kind,steps=steps,end=end,reached=reached)
        if n>1 and kind=="cyclical" and reached:
            sym=f"C{n}"
            notes.append(f"C{n} на шаге {reached[0]}")
        elif n>1:
            sym="noC3"
            notes.append(f"C{n} задана, шаг не достигнут")
        else:
            sym="P1"
            notes.append(f"NCS = {n}")
        tag=re.search(r"(?:step(\d+)|(\d+)step)",str(p.relative_to(vol)),re.I)
        series=("_run"+(tag[1] or tag[2])) if tag else ""
        if tag:
            notes.append("серия "+series[4:])
    else:
        method="DAMMIN" if p.parent.name=="dammin" else "GASBORI"
        sym=group.split("_")[1].upper()
        series=""
        if method=="GASBORI" and not re.search("finished on",p.with_suffix(".log").read_text(errors='replace')):
            j=re.search(r"j:\s*(\d+)",p.read_text(errors="replace"))[1]
            notes.append("прерван на шаге "+j)
            series="_j"+j
        if method=="DAMMIN" and key=="o7" and sym=="P3":
            notes.append("проверить полноту сборки")
    return f"{key}_{method}_{sym}{series}",method,form,sym,", ".join(notes),meta

def register(root,out):
    vol=root/"step8_volumes"
    paths=sorted(p for p in vol.rglob("*") if
        p.name.endswith("_01.mrc") or (p.suffix==".pdb" and
        (p.parent.name in ("gasberi","gasbori") or p.name.endswith("-1.pdb")) and "aligned" not in p.stem))
    if not paths:
        raise FileNotFoundError(vol)
    dst=out/"aligned"
    dst.mkdir(parents=True,exist_ok=True)
    records=[]
    refs={}
    for form in ("monomer","oligomer"):
        ref=root/(form+".pdb")
        shutil.copyfile(ref,dst/ref.name)
        xyz=points(ref)
        center=xyz.mean(0)
        refs[form]=xyz,center,ref_fields(xyz-center)
    for path in paths:
        name,method,form,sym,notes,meta=classify(path,vol)
        if any(r["id"]==name for r in records):
            raise ValueError("Повторное имя "+name)
        print(name,notes,flush=True)
        y,c,fields=refs[form]
        if method=="DENSS":
            x,w=density_points(path)
        else:
            x=points(path)
            w=np.ones(len(x))
        w/=w.sum()
        b=w@x
        candidates={}
        for sign,key in [(1,"direct"),(-1,"mirror")]:
            cc,A,delta=search(x-b,w,y-c,fields,sign)
            t=c+delta-A@b
            mat=np.eye(4)
            mat[:3,:3]=A
            mat[:3,3]=t
            assert np.allclose(A.T@A,np.eye(3),atol=1e-6)
            candidates[key]=dict(CC=cc,matrix=mat.tolist())
        best=max(candidates,key=lambda k:candidates[k]["CC"])
        matrix=np.array(candidates[best]["matrix"])
        A,t=matrix[:3,:3],matrix[:3,3]
        z=x@A.T+t
        rotation=A if best=="direct" else A@REFLECT
        angle=np.rad2deg(Rotation.from_matrix(rotation).magnitude())
        fname=name+path.suffix
        extras={"iso":None,"integral_ratio":None,"bead_to_CA_A":None,"CA_to_bead_A":None,"NN_RMS_A":None}
        if method=="DENSS":
            extras["iso"],extras["integral_ratio"]=map_in_reference(path,dst/fname,A,t,c)
        else:
            save_beads(dst/fname,z)
            u=cKDTree(y).query(z)[0]
            v=cKDTree(z).query(y)[0]
            extras.update(bead_to_CA_A=float(u.mean()),CA_to_bead_A=float(v.mean()),
                          NN_RMS_A=float(np.sqrt(((u*u).mean()+(v*v).mean())/2)))
        row=dict(id=name,form=form,method=method,sym=sym,notes=notes,
                 CC=candidates[best]["CC"],hand=best,CC_direct=candidates["direct"]["CC"],
                 CC_mirror=candidates["mirror"]["CC"],angle_deg=float(angle),
                 tx_A=t[0],ty_A=t[1],tz_A=t[2],shift_A=float(np.linalg.norm(t)),
                 center_gap_A=float(np.linalg.norm(w@z-c)),
                 n_points=len(x),**extras,source=path.relative_to(root).as_posix(),file=fname)
        row.update({f"A{i+1}{j+1}":float(A[i,j]) for i in range(3) for j in range(3)})
        row.update(dict(matrix=matrix.tolist(),inverse=np.linalg.inv(matrix).tolist(),
                     candidates=candidates,ref_center=c.tolist(),input_center=b.tolist(),ncs_info=meta,
                     sha256=sha(path),reference_sha256=sha(dst/(form+".pdb"))))
        records.append(row)
        print("   CC %.4f, %s, gap %.2f A"%(row["CC"],best,row["center_gap_A"]),flush=True)
    (out/"transforms.json").write_text(json.dumps(dict(sigma_A=SIGMA,dx_A=DX,mass=MASS,models=records),
        ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    keys=list(records[0]); keys=keys[:keys.index("matrix")]
    with (out/"metrics.csv").open("w",encoding="utf-8-sig",newline="") as fp:
        wr=csv.DictWriter(fp,keys,delimiter=";",extrasaction="ignore")
        wr.writeheader()
        for row in records:
            wr.writerow({k:f"{v:.9g}" if isinstance(v,float) else v for k,v in row.items()})

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--root",type=Path,default=ROOT)
    parser.add_argument("--out",type=Path,default=HERE/"results")
    args=parser.parse_args()
    register(args.root,args.out)
