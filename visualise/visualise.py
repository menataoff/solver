# запускаем из корня проекта через ./visualise.sh
# здесь можно выбрать папки, сравниваемые решения и названия рисунков
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from visualiser import Visualiser


results = Path("results")
plots = results / "plots"
vis = Visualiser()
style = "both"  # line — линия, points — точки, both — точки на линии

tasks = {"sod": "Задача Сода", "smooth": "Гладкая волна плотности"}
for i in range(1, 6):
    tasks[f"toro{i}"] = f"Торо {i}"

methods = {
    "godunov": "Годунов", "gk": "ГК", "gkr": "ГКР", "semenov": "Семёнов",
    "eno3": "ENO-3", "weno5": "WENO-5", "maccormack": "Мак-Кормак"
}


def available(path):
    return path.is_file() and not path.with_suffix(".error.txt").exists()


def profiles(files, title, output, task=None):
    exact = results / "riemann_exact_profiles" / f"{task}.csv"
    if task and available(exact):
        files = {"Точное решение": exact, **files}

    styles = ["line" if p.parent.name == "riemann_exact_profiles" else style for p in files.values()]
    vis.plot_profile(list(files.values()), labels=list(files), title=title, style=styles,
                     save_path=plots / output, show=False)


def plot_series(folder, files):
    name = folder.name
    task, _, study = name.partition("_")
    title = tasks.get(task, task)
    output = Path(name)

    if study == "cross_viscosity_energy":
        energies = {"internal": "Внутренняя энергия", "total": "Полная энергия",
                    "weighted": "Схема с весами"}
        viscosity = {"q0": "Без вязкости", "q1": "Линейная",
                     "q2": "Квадратичная", "q12": "Смешанная"}
        for energy, label in energies.items():
            group = {viscosity[p.stem.split("_")[1]]: p for p in files
                     if p.stem.startswith(energy)}
            if group:
                profiles(group, f"{title} · Крест · {label}", output / f"{energy}.png", task)

        group = {energies[p.stem.split("_")[0]]: p for p in files if "_q12_" in p.stem}
        if group:
            profiles(group, f"{title} · Крест · Смешанная вязкость", output / "energy.png", task)
        return

    if name.startswith("adv_step_sin2"):
        label = "Семёнов" if name.endswith("semenov") else "Сравнение схем"
        for n in (100, 400):
            group = {p.stem.split("_N")[0]: p for p in files if p.stem.endswith(f"_N{n}")}
            if group:
                profiles(group, f"Ступенька и sin² · {label} · Пять периодов · N = {n}", output / f"N{n}.png")
        return

    if study == "maccormack_viscosity":
        group = {p.stem.split("_")[0].replace("k", "κ = "): p for p in files if "_N200" in p.stem}
        base = results / "sod_maccormack_convergence/N200.csv"
        if available(base):
            group["κ = 1"] = base
        profiles(group, "Задача Сода · Мак-Кормак · Влияние вязкости", output / "kappa.png", task)
        files = sorted((p for p in files if p.stem.startswith("k0_")), key=lambda p: len(p.stem))

    if study == "maccormack_cfl":
        for i in range(0, len(files), 4):
            group = {"CFL = " + p.stem[1:].split("_")[0]: p for p in files[i:i+4]}
            profiles(group, f"{title} · Мак-Кормак · Шаг по времени", output / f"cfl_{i//4+1}.png", task)
        return

    if study == "eno3_conservative":
        group = {"Консервативные": files[0]}
        other = results / f"{task}_eno3_convergence/N100.csv"
        if available(other):
            group["Характеристические"] = other
        profiles(group, f"{title} · ENO-3 · Переменные реконструкции", output / "variables.png", task)
        return

    if study.endswith("_convergence"):
        title += " · " + methods.get(study.split("_")[0], study)
    elif name.startswith("lin_sine_"):
        title = "Перенос синусоиды · " + name.removeprefix("lin_sine_").removesuffix("_order")
    else:
        title = {
            "godunov_fluxes": f"{title} · Годунов · Потоки на гранях",
            "maccormack_viscosity": "Задача Сода · Мак-Кормак · κ = 0",
            "maccormack_alternation": "Задача Сода · Мак-Кормак · Чередование направлений",
            "weno5_fixed_cfl": "Гладкая волна · WENO-5 · CFL = 0.4",
            "maccormack_order": "Уравнение Хопфа · Мак-Кормак",
        }.get(study, name)

    if files:
        profiles({p.stem: p for p in files}, title, output / "profiles.png", task)


def compare_methods():
    for task, title in tasks.items():
        for n in ([160] if task == "smooth" else [100, 200]):
            group = {}
            for method, label in methods.items():
                path = results / f"{task}_{method}_convergence/N{n}.csv"
                if available(path):
                    group[label] = path
            if group:
                profiles(group, f"{title} · Сравнение схем · N = {n}",
                         f"compare/{task}_N{n}.png", task)


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_faces(path):
    # под плотностью показываем вклад каждого шаблона своим цветом
    profile = path.with_name(path.name.replace("_faces.csv", ".csv"))
    if not available(profile):
        return
    data = pd.read_csv(profile)
    faces = pd.read_csv(path)
    groups = faces.groupby(["side", "component"])
    fig, axes = plt.subplots(len(groups) + 1, figsize=(10, 5), sharex=True,
                             height_ratios=[8] + [1] * len(groups), layout="constrained")
    task, method, study = path.parent.name.split("_", 2)
    fig.suptitle(f"{tasks[task]} · {methods[method]} · {study} · {profile.stem}")
    axes[0].plot(data.x, data.rho, vis.line_format(style), markersize=3)
    axes[0].set_ylabel("Плотность  ρ")
    colors = ["#2563eb", "#e68a17", "#129574"]
    for ax, ((side, component), rows) in zip(axes[1:], groups):
        ax.stackplot(rows.x, rows.w0, rows.w1, rows.w2, colors=colors,
                     labels=["S₀", "S₁", "S₂"], step="mid")
        ax.set_ylabel(f"{side} {component}", rotation=0, ha="right", va="center")
        ax.set_yticks([])
        ax.set_ylim(0, 1)
    handles, labels = axes[1].get_legend_handles_labels()
    axes[0].legend(handles, labels, ncol=3, loc="best")
    axes[-1].set_xlim(faces.x.min(), faces.x.max())
    axes[-1].set_xlabel("x")
    save(fig, plots / path.parent.name / path.with_suffix(".png").name)


def plot_reconstruction(files):
    table = pd.concat(pd.read_csv(path) for path in files)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), layout="constrained")
    fig.suptitle("Реконструкция синусоиды · §15б.11")
    for scheme, rows in table.groupby("scheme"):
        axes[0].loglog(rows.N, rows.Linf, "o-", label=scheme)
        if rows.passes.max() > 0:
            axes[1].plot(rows.N, rows.passes, "o-", label=scheme)
    axes[0].set_ylabel("Максимальная ошибка")
    axes[1].set_ylabel("Число проходов")
    for ax in axes:
        ax.set_xlabel("Число ячеек N")
        ax.grid(alpha=0.25)
        ax.legend()
    save(fig, plots / "recon_sin_semenov/errors.png")


def main():
    for folder in sorted(results.iterdir()):
        if not folder.is_dir() or folder == plots:
            continue
        print(folder.name)
        files = []
        for path in sorted(folder.glob("*.csv")):
            if not available(path):
                continue
            if path.stem.endswith("_faces"):
                plot_faces(path)
            elif path.stem.endswith("_history"):
                vis.animate_profile(path, title=folder.name, show=False, style=style,
                                    save_path=plots / folder.name / path.with_suffix(".gif").name)
            elif folder.name == "riemann_exact_profiles":
                profiles({"Точное решение": path}, tasks.get(path.stem, path.stem),
                         f"{folder.name}/{path.stem}.png")
            else:
                files.append(path)

        if not files:
            continue
        files.sort(key=lambda p: int(p.stem.split("N")[-1]) if p.stem.startswith("N") else 0)
        if folder.name == "recon_sin_semenov":
            plot_reconstruction(files)
        else:
            plot_series(folder, files)

    compare_methods()


if __name__ == "__main__":
    main()
