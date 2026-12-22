"""Локальная сверка численных допусков зачёта по results/table.csv."""
import pandas as pd


def check():
    table = pd.read_csv("results/table.csv")
    data = table[(table.status == "ok") & table.flux.isin(["none", "hllc"])]
    problems = []

    def require(condition, label):
        if not condition:
            problems.append(label)

    def limit(scheme, test, n, upper=None, lower=0, field="L1"):
        rows = data[(data.scheme == scheme) & (data.test == test)]
        values = rows[rows.N == n][field]
        require(len(values) == 1 and values.iloc[0] >= lower and
                (upper is None or values.iloc[0] <= upper), f"{scheme} {test} N={n} {field}")

    for test, targets in {
        "lin_sine": dict(upwind=.85, lax_friedrichs=.85, lax_wendroff=1.85, beam_warming=1.85, maccormack=1.9),
        "smooth": dict(godunov=.85, gkr=1.8, eno3=2.7, weno5=4.5, maccormack=1.8),
        "hopf": dict(maccormack=1.85)
    }.items():
        for scheme, order in targets.items():
            rows = data[(data.scheme == scheme) & (data.test == test)].sort_values("N")
            require(len(rows) >= 2 and rows.order.iloc[-1] >= order, f"порядок {scheme} {test}")

    for scheme in ["tvd_minmod", "tvd_superbee", "semenov_sim"]:
        limit(scheme, "adv_step", 100, 1e-10, field="TV_growth")
    limit("lax_wendroff", "adv_step", 100, lower=.001, field="TV_growth")
    limit("semenov_sim", "recon_sin", 256, 7.5e-5, field="Linf")
    for scheme, step, sine in [("semenov_mm", .064, .009), ("semenov_sim", .047, .0057)]:
        limit(scheme, "adv_step", 100, step)
        limit(scheme, "adv_sin2", 100, sine)
    limit("eno3", "smooth", 160, 1e-5)
    limit("weno5", "smooth", 160, 5e-8)
    for i, (eno, weno) in enumerate(zip([.0086,.018,.16,.5,.06], [.0074,.015,.14,.42,.048]), 1):
        limit("eno3", f"toro{i}", 100, eno)
        limit("weno5", f"toro{i}", 100, weno)
    limit("maccormack", "lin_sine", 160, 5.6e-4)
    limit("maccormack_k0", "sod", 200, lower=.02)
    for test, bound in dict(sod=.0065, toro1=.0081, toro3=.21, toro4=.6).items():
        limit("maccormack", test, 200, bound)

    methods = {"godunov", "gk", "gkr", "semenov", "eno3", "weno5", "maccormack"}
    for test in ["sod"] + [f"toro{i}" for i in range(1,6)]:
        flux = table[(table.test == test) & (table.scheme == "godunov") & (table.N == 100)]
        require(set(flux.flux) == {"exact", "roe", "osher", "hll", "hllc"}, f"потоки {test}")
        for n in ([50,100,200,400,800] if test == "sod" else [100,200]):
            require(methods <= set(data[(data.test == test) & (data.N == n)].scheme), f"{test} N={n}")
    require(methods <= set(data[(data.test == "smooth") & (data.N == 160)].scheme), "smooth")
    for test, modes in [("sod", ["0","1","2","12"]), ("toro3", ["2","12"])]:
        schemes = set(data[(data.test == test) & (data.N == 200)].scheme)
        require(all("cross_q"+m in schemes for m in modes), f"крест {test}")
    require((table.loc[table.status == "ok", "cpu_s"] > 0).all(), "время расчёта")
    require(table.loc[table.status == "failed", ["L1","Linf"]].isna().all().all(), "ошибки остановок")
    if problems:
        raise ValueError("Нарушены допуски или состав таблицы — " + ", ".join(problems))
    print("Состав таблицы и контрольные численные допуски проверены")


if __name__ == "__main__":
    check()
