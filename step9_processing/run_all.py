"""PyMOL: run C:/.../6VXX_PyMOL/run_all.py
Или из PowerShell: python run_all.py
Каждый запуск создаёт НОВЫЙ каталог. Для просмотра готового сеанса откройте results/6VXX.pse.
"""
import os
import subprocess
import sys
import datetime
from pathlib import Path

HERE = Path(globals().get('__script__', globals().get('__file__','run_all.py'))).resolve().parent
ROOT = Path(r"D:/БиоФизика/биофизика 7 семестр/рентген/6VXX")
PYTHON = Path.home() / "AppData/Local/Programs/Python/Python311/python.exe"
PYMOL = Path(r"D:/pyMol/python.exe")
PIXELS = 0  # 0 — только сеанс. 1000 — ещё 39 PNG (или по 3 на каждый новый объект).
# При необходимости укажите другую установку Python с NumPy и SciPy.

def rebuild():
    active = 'pymol.cmd' in sys.modules
    if active:
        from pymol import cmd
        if cmd.get_names("all"):
            raise RuntimeError("Откройте отдельное пустое окно PyMOL перед запуском.")
    py = PYTHON if active else Path(sys.executable)
    if not py.exists() or (not active and not PYMOL.exists()):
        raise FileNotFoundError("Проверьте значения PYTHON и PYMOL в run_all.py")
    target=HERE/("run_"+datetime.datetime.now().strftime("%Y%m%d_%H%M%S_%f"))
    target.mkdir()
    env=os.environ.copy()
    for k in ("PYTHONHOME","PYTHONPATH","PYMOL_PATH","PYMOL_DATA","PYMOL_SCRIPTS"):
        env.pop(k,None)
    env.update(PYTHONIOENCODING="utf-8",SAXS_RESULTS=str(target),SAXS_PIXELS=str(PIXELS),
               SAXS_SESSION="yes")
    env["PATH"]=os.pathsep.join(map(str,[py.parent,py.parent/'DLLs',env["PATH"]]))
    print("Registering models:",target,flush=True)
    with (target/"alignment.log").open("w",encoding="utf-8") as log:
        proc=subprocess.run([str(py),"-B","-u",str(HERE/"align_shapes.py"),"--root",str(ROOT),
                             "--out",str(target)],env=env,cwd=HERE,stdout=log,stderr=subprocess.STDOUT,
                             creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    if proc.returncode:
        raise RuntimeError((target/"alignment.log").read_text(encoding="utf-8")[-900:])
    if active:
        keys=['SAXS_RESULTS','SAXS_PIXELS','SAXS_SESSION']
        previous={k:os.environ.get(k) for k in keys}
        try:
            os.environ.update({k:env[k] for k in keys})
            module={"__file__":str(HERE/'render_pymol.py'),"__name__":"render_pymol"}
            exec(compile((HERE/'render_pymol.py').read_bytes(),str(HERE/'render_pymol.py'),"exec"),module)
            module['build']()
        finally:
            for k,v in previous.items():
                if v is None:
                    os.environ.pop(k,None)
                else:
                    os.environ[k]=v
    else:
        d=PYMOL.parent
        env.update(PYMOL_PATH=str(d/"share/pymol"),PYMOL_DATA=str(d/"share/pymol/data"),
                   PATH=os.pathsep.join(map(str,[d,d/'Library/bin',d/'DLLs',env["PATH"]])))
        subprocess.run([str(PYMOL),"-B",str(HERE/"render_pymol.py")],cwd=HERE,env=env,check=True)
    print("PyMOL:",target/"6VXX.pse",flush=True)

rebuild()
