"""Пункт 9. Кривые рассеяния и нормированные остатки для 6VXX."""
from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt

root = Path(r"D:/БиоФизика/биофизика 7 семестр/рентген/6VXX")
only_800 = False       # True — только серии из папок 800step
show_gas_step58 = True # Включить предварительную подгонку GASBORI
save_dir = None        # Для записи PNG укажи, например, Path("step9_new")


def denss_status(path):
    log = path.with_name(path.name.replace("_map.fit", ".log"))
    text = log.read_text(encoding="utf-8", errors="replace")
    if "FINISHED DENSITY REFINEMENT" not in text:
        raise ValueError(f"Расчёт не завершён, проверь {log.name}")
    order = int(re.search(r"NCS:\s*(\d+)", text)[1])
    end = int(re.search(r"Number of steps:\s*(\d+)", text)[1])
    if order <= 1:
        return "P1", f"конец {end}", "P1"
    kind = re.search(r"NCS Type:\s*(\w+)", text)[1].lower()
    if kind != "cyclical" or order != 3:
        raise ValueError(f"Проверь тип симметрии в {log.name}")
    raw = re.search(r"NCS Steps:\s*\[([^\]]*)\]", text)[1]
    steps = sorted(map(int, re.findall(r"\d+", raw)))
    # В RAW 2.4.2 на шаге s выравниваются оси, на s+1 усредняется плотность.
    # При остановке в этой же итерации RAW выходит до сохранения newrho.
    applied = [s for s in steps if end > s + 1]
    if applied:
        return "C3", f"NCS {applied}, конец {end}", "C3"
    first = str(steps[0]) if steps else "нет"
    return "без усреднения C3", f"первый NCS {first}, конец {end}", "noC3"


def read_profile(path, ref, provisional=False):
    data = np.loadtxt(path, skiprows=1, ndmin=2)
    if not np.isfinite(data).all() or len(data) not in (len(ref), len(ref)-1):
        raise ValueError(f"Проверь число точек и значения в {path}")
    q0, obs0, sig0 = ref[:len(data)].T
    if not np.allclose(data[:, 0], q0, rtol=0, atol=5.1e-6):
        raise ValueError(f"Другая сетка q в {path}")
    if provisional:
        # В промежуточном GASBORI .fit нет ошибок. Берём их и Iнабл из noise.
        return q0, obs0, sig0, data[:, 2]
    q, obs, sig, model = data.T
    scale = np.median(sig / sig0)
    if (np.any(sig <= 0) or not np.allclose(obs, scale*obs0, rtol=3e-5)
            or not np.allclose(sig, scale*sig0, rtol=3e-5)):
        raise ValueError(f"Проверь наблюдения и σ в {path}")
    return q, obs, sig, model


def plot_fit(q, obs, sig, model, title):
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.6), sharex=True)
    fig.suptitle(title, fontsize=11)
    a.errorbar(q, obs, yerr=sig, fmt="k.", ms=4, ecolor="gray",
               elinewidth=0.8, label="Данные")
    a.plot(q, model, "r-", lw=1.2, label="Модель")
    if np.all(obs > sig) and np.all(model > 0):
        a.set_yscale("log")
    else:
        a.set_yscale("symlog", linthresh=np.median(sig))
    a.set_ylabel("I(q), отн. ед.")
    a.legend(fontsize=9)
    b.plot(q, (obs-model)/sig, "b.", ms=4)
    b.axhline(0, color="k", lw=0.8)
    for y in (-1, 1):
        b.axhline(y, color="gray", ls="--", lw=0.7)
    b.set_ylabel(r"$(I_{\rm exp}-I_{\rm model})/\sigma$")
    for ax in (a, b):
        ax.set_xlabel(r"$q$, Å$^{-1}$")
        ax.set_xlim(0, q[-1]*1.03)
    fig.tight_layout()
    return fig


def make_plots(root, only_800=False, show_gas_step58=True, save_dir=None, show=True):
    root = Path(root)
    vol = root / "step8_volumes"
    paths = sorted([*vol.rglob("*_01_map.fit"), *vol.rglob("*.fir")])
    gas = vol / "oligomer/q7_P1/gasberi/o7_P1_gas.fit"
    if show_gas_step58 and gas.exists() and not gas.with_suffix(".fir").exists():
        paths.append(gas)
    drawn = []
    for path in paths:
        form, group = path.relative_to(vol).parts[:2]
        new = bool(re.search(r"800step|step800", str(path.relative_to(vol)), re.I))
        if only_800 and not new:
            continue
        name, prefix, dmax = {"monomer": ("Мономер", "m", 153.28),
                              "oligomer": ("Тример", "o", 152.85)}[form]
        k = int(re.match(r"q(\d+)", group)[1])
        full = np.loadtxt(root / "noise" / f"{prefix}_full.dat")
        ref = full[full[:, 0] <= k*np.pi/dmax]
        q, obs, sig, model = read_profile(path, ref, path == gas)
        if path == gas:
            label = "GASBORI P1, шаг 58 (предварительно)"
            key = "P1_GASBORI_step58"
        elif path.suffix == ".fir":
            method = "DAMMIN" if path.parent.name == "dammin" else "GASBORI"
            sym = group.split("_")[1]
            label, key = f"{method} {sym}", f"{sym}_{method}"
        else:
            sym, details, tag = denss_status(path)
            series = "серия step800, " if new else ""
            label = f"DENSS, {series}{sym} ({details})"
            key = f"DENSS_{tag}_{path.stem.removesuffix('_01_map')}"
        title = f"{name}, K = {k}, {label}"
        fig = plot_fit(q, obs, sig, model, title)
        if save_dir is not None:
            Path(save_dir).mkdir(parents=True, exist_ok=True)
            fig.savefig(Path(save_dir) / f"{prefix}{k}_{key}.png", dpi=160)
        if show:
            plt.show()
        plt.close(fig)
        drawn.append(path.name)
    if not drawn:
        raise FileNotFoundError(f"Нет подходящих подгонок в {vol}")
    return drawn


if __name__ == "__main__":
    plotted = make_plots(root, only_800, show_gas_step58, save_dir)
    print(f"Построено рисунков — {len(plotted)}")
