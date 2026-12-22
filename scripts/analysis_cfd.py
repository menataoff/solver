"""Ошибки средних по ячейкам и диагностика серий зачёта."""
from pathlib import Path
import platform
import subprocess

import numpy as np
import pandas as pd

raw = Path("build/studies")
results = Path("results")
compare = results / "compare"
gas_methods = ["godunov", "gk", "gkr", "semenov", "eno3", "weno5", "maccormack"]


def exact_values(test, x, t, references):
    if test == "combined":
        z = (x-t) % 1
        return np.where((z > .45) & (z < .95), np.sin(2*np.pi*(z-.45))**2,
                        ((z > .1) & (z < .3)).astype(float))
    if test == "hopf":
        # до пересечения характеристик восстанавливаем основание x - qt
        q = np.full_like(x, 0.5)
        for _ in range(12):
            phase = 2*np.pi*(x-q*t)
            q -= (q - .5 - .25*np.sin(phase)) / (1 + .5*np.pi*t*np.cos(phase))
        return q
    ref = references[test]
    return np.interp(x, ref.x, ref.rho)


def errors(test, cells, t, references):
    left = cells.x_left.to_numpy()
    dx = (cells.x_right - cells.x_left).to_numpy()
    # квадратура по физическим границам, в том числе на движущейся сетке
    x = left[:, None] + dx[:, None] * (np.arange(50) + .5) / 50
    if test in ("smooth", "lin_sine"):
        sine = np.sin(2*np.pi*(left + dx/2 - t))*np.sinc(dx)
        exact = 1 + .2*sine if test == "smooth" else sine
    else:
        exact = exact_values(test, x, t, references).mean(axis=1)
    values = cells.rho.fillna(cells.q).to_numpy()
    err = np.abs(values - exact)
    if not np.all(np.isfinite(err)) or not np.all(dx > 0):
        raise ValueError(f"Некорректная сетка или решение {test}")
    masks = {test: dx > 0}
    if test == "combined":
        masks = {"adv_step": cells.x < .4, "adv_sin2": cells.x > .4}
    for name, mask in masks.items():
        yield dict(test=name, L1=dx[mask] @ err[mask], Linf=err[mask].max())


def widths(cells, ref):
    # переход 90–10% между соседними плато Сода, в ячейках равномерной сетки
    a, b, c = np.interp([.60, .77, .94], ref.x, ref.rho)
    x, rho = cells.x.to_numpy(), cells.rho.to_numpy()

    def width(left, right, center):
        def crossing(level):
            y = rho - (right + level*(left-right))
            ids = np.where((y[:-1] >= 0) & (y[1:] < 0))[0]
            if not len(ids):
                return np.nan
            i = ids[np.argmin(abs(x[ids]-center))]
            return x[i] + (x[i+1]-x[i])*y[i]/(y[i]-y[i+1])
        return (crossing(.1)-crossing(.9))*len(x)

    peak = rho[(x > .61) & (x < .75)].max()
    return dict(contact_cells=width(a,b,.6855), shock_cells=width(b,c,.8504),
                overshoot_pct=100*max(0, peak/a-1))


def closed_energy(cells):
    # на стенке u_0=0, в профиле дана полусумма двух узловых скоростей
    left = energy = 0.
    for cell in cells.itertuples():
        right = 2*cell.u-left
        energy += (cell.p/(.4*cell.rho) + .25*(left**2+right**2)) * .5625/len(cells)
        left = right
    return (energy-1.375)/1.375


def machine():
    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        cpu = next((line.split(":",1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")), cpu)
    compiler = subprocess.check_output(["c++", "--version"], text=True).splitlines()[0]
    (compare / "machine.txt").write_text(f"{platform.platform()}\n{cpu}\n{compiler}\n"
        "Release, C++17, 1 thread, std::clock, excludes CSV and TV diagnostics\n")


def analyse():
    compare.mkdir(parents=True, exist_ok=True)
    machine()
    runs = pd.read_csv(raw / "runs.csv")
    stats = pd.read_csv(raw / "stats.csv").drop(columns="scheme")
    points = pd.read_csv(raw / "solutions.csv").groupby("run_id")
    references = {r.test: pd.read_csv(raw / (r.stem+".csv")) for r in runs.itertuples() if r.scheme=="exact"}
    failed = runs[runs.error.notna()].merge(stats, on="run_id", validate="one_to_one")
    failed.to_csv(results / "failures.csv", index=False)
    ok = runs[runs.error.isna() & ~runs.scheme.isin(["exact","recon"])]
    data = ok.merge(stats, on="run_id", how="left", validate="one_to_one")
    rows = []
    for _, run in data.iterrows():
        cells = points.get_group(run.run_id)
        if len(cells) != run.N or not run.cpu_s > 0:
            raise ValueError(run.stem)
        row = run.to_dict()
        if run.variant == "walls":
            row["energy_error"] = closed_energy(cells)
            rows.append(row)
            continue
        if run.test == "sod" and run.N == 200 and run.scheme in gas_methods + ["maccormack_k0"]:
            row.update(widths(cells, references["sod"]))
        for measures in errors(run.test, cells, run.t_end, references):
            rows.append({**row, **measures})

    for run in runs[runs.scheme == "recon"].itertuples():
        table = pd.read_csv(raw / (run.stem+".csv"))
        for r in table.itertuples():
            rows.append(dict(scheme=r.scheme, test="recon_sin", flux="none", N=r.N, CFL=0,
                             t_end=0, steps=0, Linf=r.Linf, cpu_s=r.cpu_s, passes_total=r.passes,
                             run_id=run.run_id, variant="base", stem=run.stem))

    table = pd.DataFrame(rows)
    table["status"] = "ok"
    # отказ также является исходом опыта. t_end — достигнутое время, нормы отсутствуют
    table = pd.concat([table, failed.assign(status="failed")], ignore_index=True)
    table = table.drop(columns=["error", "requested_cfl", "requested_flux"])
    columns = "scheme flux test N CFL t_end L1 Linf cpu_s steps TV_growth".split()
    table = table[columns + [c for c in table if c not in columns]]
    table = table.sort_values(["test", "scheme", "variant", "flux", "N"])
    table["order"] = np.nan
    groups = ["test","scheme","variant","flux","energy","kappa"]
    for _, group in table.groupby(groups, dropna=False):
        if len(group) < 2 or not group.N.is_unique:
            continue
        error = group.L1.fillna(group.Linf)
        table.loc[group.index, "order"] = -np.log(error/error.shift()) / np.log(group.N/group.N.shift())
    primary = (table.variant == "base") & (table.scheme != "centered")
    table[primary].to_csv(results / "table.csv", index=False, float_format="%.12g")
    table[~primary].to_csv(results / "variants.csv", index=False, float_format="%.12g")
    table[table.contact_cells.notna()].to_csv(compare / "widths.csv", index=False)
    print(f"Основных строк {primary.sum()}, дополнительных {(~primary).sum()}, остановок {len(failed)}")
    return table[table.status == "ok"], references, failed


if __name__ == "__main__":
    analyse()
