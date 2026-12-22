"""Из корня solver: bash run.sh one.py [config.yaml]"""
from datetime import datetime
from pathlib import Path
import subprocess
import sys
import re
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml


def run(path):
    cfg = yaml.safe_load(path.read_text(encoding="utf-8-sig"))
    problem = cfg.get("problem", {})
    name = problem.get("test", path.stem)
    task = cfg.get("tasks", {}).get(name, {})
    method = cfg["method"]
    scheme = method["scheme"]
    flux = method.get("solver", "")
    cavity = scheme == "maccormack_2d"
    numerical = not cavity and scheme != "none"
    title = "  /  ".join(str(x) for x in (name, scheme, flux) if x and x != "none")
    if scheme == "rk3":
        title += "  /  " + method.get("reconstruction", cfg.get("schemes", {}).get("rk3", {}).get("reconstruction", ""))
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    folder = Path("results/one") / (stamp + "_" + re.sub(r"[^a-zA-Z0-9_-]", "_", str(name)))
    folder.mkdir(parents=True)
    print("Папка запуска:", folder, flush=True)

    # Сохраняем исходник как есть. Изменяем вывод только в копии для запуска.
    shutil.copyfile(path, folder / "original.yaml")~
    out = cfg.setdefault("output", {})
    if out.get("mode") == "point":
        print("Для графика будет рассчитан полный профиль вместо одной точки.")
    profile = folder / "profile.csv"
    out.update(destination="file", file=str(profile), mode="profile", overwrite=True)
    if out.get("reconstruction_file"):
        out["reconstruction_file"] = str(folder / "reconstruction.csv")
    if numerical:
        out.update(tables=str(folder), run_id=1)
    else:
        for key in ("tables", "run_id", "timing"):
            out.pop(key, None)
    if scheme == "none":
        out.setdefault("points", 8001)
    case = folder / "input.yaml"
    case.write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True), encoding="utf-8")
    subprocess.run(["bash", "run.sh", str(case)], check=True)

    time = out.get("sample_time", task.get("output", {}).get("sample_time"))
    if cavity:
        def layer_time(p):
            return float(p.stem.split("_t_")[-1])
        last = max(folder.glob("profile_t_*.csv"), key=layer_time)
        time = layer_time(last)
        shutil.copyfile(last, profile)
    data = pd.read_csv(profile)
    if data.empty or not np.isfinite(data.to_numpy()).all():
        raise ValueError("Пустой профиль или нечисловые результаты.")
    if numerical:
        stats = pd.read_csv(folder / "stats.csv", keep_default_na=False).iloc[-1]
        time = stats.t_end
        print(f"N = {stats.N}   CFL = {stats.CFL:g}   Шагов: {stats.steps}   CPU: {stats.cpu_s:.5g} с")
    labels = {"rho": "Плотность  ρ", "u": "Скорость  u", "v": "Скорость  v",
              "p": "Давление  p", "q": "Переносимая величина  q"}
    keys = [k for k in labels if k in data]
    summary = data[keys].agg(["min", "max"]).T
    summary.index.name = "variable"
    summary.to_csv(folder / "summary.csv")
    print(summary.to_string())
    fig, axes = plt.subplots(2 if cavity else len(keys), 2 if cavity else 1,
                             figsize=(11, 8 if cavity else 2.45 * len(keys) + 1.4),
                             squeeze=False, layout="constrained")
    fig.suptitle(title + (f"     •     t = {float(time):.6g}" if time is not None else ""),
                 fontsize=16, color="#17294b", weight="bold")
    for ax, k, color in zip(axes.flat, keys, ["#1854b0", "#008176", "#bd561b", "#7144ab"]):
        ax.set_title(labels[k], loc="left", fontsize=12, color="#253956")
        if cavity:
            z = data.pivot(index="y", columns="x", values=k)
            mesh = ax.pcolormesh(z.columns, z.index, z.values, shading="auto", cmap="viridis")
            fig.colorbar(mesh, ax=ax)
            ax.set_aspect("equal")
            ax.set_ylabel("y")
        else:
            ax.plot(data.x, data[k], color=color, lw=1.9, marker="." if len(data)<40 else None)
            ax.grid(color="#e2e8f0")
            ax.margins(x=0.01)
        ax.set_xlabel("x")
        ax.spines[["right","top"]].set_visible(False)
    fig.savefig(folder / "profile.png", dpi=160)
    plt.close(fig)
    print("График:", (folder / "profile.png").resolve())
    print("Таблицы:", ", ".join(sorted(p.name for p in folder.glob("*.csv") if "_t_" not in p.name)))


if __name__ == "__main__":
    try:
        if len(sys.argv) > 2:
            raise ValueError("Запуск: bash run.sh one.py [config.yaml]")
        run(Path(sys.argv[1] if len(sys.argv) == 2 else "config.yaml"))
    except subprocess.CalledProcessError:
        sys.exit("Расчёт остановлен. Причина выше. График не построен.")
    except (OSError, ValueError, KeyError, yaml.YAMLError) as exc:
        sys.exit(f"Проверь файл и настройки: {exc}")
