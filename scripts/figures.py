"""Рисунки исследований. Обычные профили строит Visualiser."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis_cfd import raw, results, gas_methods
from visualiser import Visualiser

vis = Visualiser()
names = dict(zip(gas_methods, ["Годунов", "ГК", "ГКР", "Семёнов", "ENO-3", "WENO-5", "Мак-Кормак"]))
names.update(maccormack_k0="Мак-Кормак, κ = 0", cross_q0="Без вязкости", cross_q1="Линейная",
             cross_q2="Квадратичная", cross_q12="Смешанная", upwind="Уголок",
             lax_friedrichs="Лакс — Фридрихс", lax_wendroff="Лакс — Вендрофф", beam_warming="Бим — Уорминг")
colors = ["#175789", "#cf531c", "#128475", "#8455a2", "#ac3057", "#686d26", "#088cb2", "#613d2c", "#29394d"]
plt.rcParams.update({"axes.prop_cycle": plt.cycler(color=colors), "axes.spines.top": False,
                     "axes.spines.right": False, "font.size": 10, "legend.fontsize": 9})


def save(fig, path):
    file = results / (path + ".png")
    file.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(file, dpi=145)
    plt.close(fig)


def chart(data, x, y, title, path, xlabel, ylabel="Ошибка L₁"):
    fig, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
    for scheme, rows in data.groupby("scheme"):
        rows = rows.sort_values("N")
        label = names.get(scheme, scheme)
        if x == "N" and len(rows) > 1:
            label += f"  p = {rows.order.iloc[-1]:.2f}"
        ax.loglog(rows[x], rows[y], ".-", label=label, markersize=9)
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    ax.grid(which="both", alpha=.2)
    ax.legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False)
    save(fig, path)


def draw(table, references):
    base = table[table.variant == "base"]
    euler = base[base.scheme.isin(gas_methods) & base.flux.isin(["none", "hllc"])]
    def curves(rows, title, path, label=None):
        task = rows.test.iloc[0]
        files, labels, styles = [], [], []
        if task in references:
            files.append(raw / f"{list(references).index(task)+1:04d}_{task}_exact.csv")
            labels.append("Точное решение")
            styles.append("line")
        for r in rows.itertuples():
            files.append(raw / (r.stem + ".csv"))
            labels.append(label(r) if label else names.get(r.scheme, r.scheme))
            styles.append("both")
        vis.plot_profile(files, labels=labels, title=title, style=styles,
                         save_path=results / (path+".png"), show=False)

    for test, title in [("smooth","Гладкая волна"), ("sod","Задача Сода")]:
        rows = euler[euler.test == test]
        chart(rows, "N", "L1", title, f"{test}/order", "Число ячеек N")
        chart(rows, "cpu_s", "L1", title, f"compare/work_precision_{test}", "Время CPU, с")
        n = 160 if test == "smooth" else 200
        curves(rows[rows.N == n], f"{title} · N = {n}", f"{test}/profiles")

    for test in references:
        title = "Задача Сода" if test == "sod" else f"Торо {test[-1]}"
        flows = base[(base.test == test) & (base.scheme == "godunov") & (base.N == 100)]
        curves(flows, f"{title} · Потоки Годунова · N = 100", f"riemann/{test}", lambda r: r.flux.upper())
        cross = base[(base.test == test) & base.scheme.str.startswith("cross")]
        if not cross.empty:
            for energy in ("internal", "total", "weighted"):
                curves(cross[cross.energy == energy], f"{title} · Крест · {energy} · N = 200", f"cross/{test}_{energy}")
        if test == "sod":
            continue
        for n in [100,200]:
            rows = euler[(euler.test == test) & (euler.N == n)]
            curves(rows, f"{title} · N = {n}", f"toro/{test}_N{n}")
        for method in ["eno3","weno5"]:
            row = euler[(euler.test == test) & (euler.N == 100) & (euler.scheme == method)].iloc[0]
            faces(row, references[test])
        curves(rows[rows.scheme.isin(["maccormack","gkr"])], f"{title} · N = 200", f"hw/maccormack/{test}")
        if test in ("toro3","toro4"):
            group = table[(table.test==test) & (table.scheme=="eno3") & (table.N==100)]
            curves(group, f"{title} · ENO-3 · N = 100", f"hw/eno3/{test}_variables",
                   lambda r: "Характеристические" if r.variant=="base" else "Консервативные")

    transport = base[base.test == "lin_sine"]
    chart(transport, "N", "L1", "Перенос синусоиды", "linear/order", "Число ячеек N")
    for n in [100,400]:
        rows = base[(base.test=="adv_step") & (base.N==n)]
        sem = rows.scheme.str.startswith(("lin_", "semenov_"))
        curves(rows[~sem], f"Пять периодов · N = {n}", f"linear/combined_N{n}")
        curves(rows[sem], f"Ограничители · N = {n}", f"hw/semenov/combined_N{n}")
    chart(base[base.test=="recon_sin"], "N", "Linf", "Реконструкция синуса",
          "hw/semenov/recon", "Число ячеек N", "Максимальная ошибка")
    smooth = table[(table.test=="smooth") & table.scheme.isin(["eno3","weno5"])].copy()
    smooth.loc[smooth.variant=="fixed_cfl","scheme"] = "WENO-5, C = 0.4"
    chart(smooth, "N", "L1", "Роль шага по времени", "hw/weno5/smooth", "Число ячеек N")
    mc = table[(table.test=="sod") & (table.N==200) & table.scheme.str.startswith("maccormack")]
    curves(mc[mc.variant!="alternate"], "Сод · Мак-Кормак · N = 200", "hw/maccormack/viscosity",
           lambda r: f"κ = {r.kappa:g}")
    curves(mc[mc.kappa==0], "Сод · Без вязкости · N = 200", "hw/maccormack/alternate",
           lambda r: "С чередованием" if r.variant=="alternate" else "Без чередования")
    scalar = base[(base.scheme=="maccormack") & base.test.isin(["lin_sine","hopf"])].copy()
    scalar["scheme"] = scalar.test
    chart(scalar,"N","L1","Мак-Кормак до образования разрыва","hw/maccormack/scalar","Число ячеек N")
    for test in ["sod", "toro1", "toro2", "toro3", "toro4", "toro5"]:
        rows = euler[(euler.test==test) & (euler.N==200) & euler.scheme.isin(["gk","gkr","semenov"])]
        curves(rows, f"{test} · Линейная реконструкция · N = 200", f"hw/semenov/{test}")


def faces(row, ref):
    data = pd.read_csv(raw / (row.stem+".csv"))
    traces = pd.read_csv(raw / (row.stem+"_faces.csv"))
    fig, axes = plt.subplots(9, figsize=(9,7), sharex=True, height_ratios=[5]+[.65]*6+[4,4],
                             layout="constrained")
    fig.suptitle(f"{names[row.scheme]} · Торо {row.test[-1]} · N = 100")
    for ax, var in zip([axes[0],axes[-2],axes[-1]], ["rho","u","p"]):
        ax.plot(ref.x, ref[var], color="#243349", label="Точное решение")
        ax.plot(data.x, data[var], "o-", color=colors[1], markersize=2.7, label=names[row.scheme])
        ax.set_ylabel({"rho":"ρ","u":"u","p":"p"}[var])
        ax.grid(alpha=.2)
    for ax, ((side, comp), f) in zip(axes[1:7], traces.groupby(["side","component"])):
        ax.stackplot(f.x, f.w0, f.w1, f.w2, colors=colors[:3], step="mid", labels=["S₀","S₁","S₂"])
        ax.set(ylabel=f"{side[0].upper()} {comp}", ylim=(0,1), yticks=[])
        ax.yaxis.label.set_rotation(0)
        ax.yaxis.label.set_horizontalalignment("right")
    handles, labels = axes[1].get_legend_handles_labels()
    axes[0].legend(frameon=False, loc="best")
    axes[-1].legend(handles, labels, loc="best", ncol=3, frameon=False)
    axes[-1].set(xlabel="x", xlim=(0,1))
    save(fig, f"hw/{row.scheme}/{row.test}")
