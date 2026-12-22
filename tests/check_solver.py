"""Запуск из корня проекта: python3 tests/check_solver.py build/solver"""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
gas = """
gas: {gamma: 1.4}
method: {solver: exact, scheme: godunov}
domain: {x_min: 0, x_max: 1, discontinuity: 0.5}
initial:
  left: {rho: 1, u: 0, p: 1}
  right: {rho: 0.125, u: 0, p: 0.1}
grid: {cells: 100, cfl: 0.5}
output: {destination: console, mode: profile, sample_time: 0.25}
"""
linear = Path("examples/linear.yaml").read_text()


def run(config):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "config.yaml"
        path.write_text(config)
        result = subprocess.run([exe, path], capture_output=True, text=True)
    assert result.returncode == 0, (config, result.stderr)
    lines = result.stdout.rsplit("x,", 1)[-1].splitlines()
    return [list(map(float, row.split(","))) for row in lines[1:]]


# CHECK: TEST_CONSERVATION
# на периодических границах суммарный поток через концы трубы равен нулю
periodic = gas + "boundary: {left: {type: periodic}, right: {type: periodic}}"
rows = run(periodic)
mass = sum(rho for x, rho, u, p in rows) / len(rows)
momentum = sum(rho*u for x, rho, u, p in rows) / len(rows)
energy = sum(p/0.4 + rho*u*u/2 for x, rho, u, p in rows) / len(rows)
assert math.isclose(mass, (1 + 0.125)/2, rel_tol=1e-10)
assert abs(momentum) < 1e-10
assert math.isclose(energy, (1 + 0.1)/2/0.4, rel_tol=1e-10)
print("Сохранение массы, импульса и полной энергии")

# контрольные точки внутри звёздных областей, x, u*, p*
toro = [(0.6, 1.36091, 0.466294), (0.5, 0, 0.00189387),
        (0.5, 19.59745, 460.894), (0.7, 8.68977, 1691.647), (0.8, 0, 460.894)]
for i, (x, velocity, pressure) in enumerate(toro, 1):
    case = Path(f"configs/riemann_exact_profiles/toro{i}.yaml").read_text()
    case = case.replace("destination: file", "destination: console")
    case = case.replace("mode: profile", f"mode: point\n  sample_x: {x}")
    (position, rho, u, p), = run(case)
    assert position == x and rho > 0
    assert math.isclose(u, velocity, abs_tol=1e-5), i
    assert math.isclose(p, pressure, rel_tol=1e-5), i
print("Точный решатель на тестах Торо 1–5")


for scheme in ("godunov", "kolgan", "gkr"):
    for flux in ("exact", "hll", "hllc", "roe", "osher"):
        config = gas.replace("scheme: godunov", "scheme: " + scheme).replace("solver: exact", "solver: " + flux)
        rows = run(config)
        assert len(rows) == 100
        assert all(rho > 0 and p > 0 and math.isfinite(u + rho + p) for x, rho, u, p in rows)
        assert 0.25 < rows[50][3] < 0.4, (scheme, flux, rows[50])
print("Сод: 15 сочетаний схем и потоков")

toro2 = Path("examples/toro2_rk3_weno5.yaml").read_text().replace("mode: point", "mode: profile")
rows = run(toro2)
assert len(rows) == 100
assert all(rho > 0 and p > 0 and math.isfinite(u + rho + p) for x, rho, u, p in rows)
print("WENO-5: положительная плотность и давление в тесте Торо 2")

eno = Path("examples/sod_rk3_eno3.yaml").read_text().replace("mode: point", "mode: profile")
eno_conservative = eno.replace(
    "  reconstruction: eno3",
    "  reconstruction: eno3\n  reconstruction_variables: conservative",
)
with tempfile.TemporaryDirectory() as folder:
    for scheme, config, components, time in (
        ("eno3", eno_conservative, {"rho", "momentum", "energy"}, 0.25),
        ("weno5", toro2, {"w1", "w2", "w3"}, 0.15),
    ):
        report = Path(folder) / f"{scheme}.csv"
        rows = run(config.rstrip() + "\n  reconstruction_file: " + json.dumps(report.as_posix()) + "\n")
        with report.open(newline="") as stream:
            diagnostics = list(csv.DictReader(stream))
        assert len(rows) == 100 and len(diagnostics) == 6 * len(rows)
        assert {row["component"] for row in diagnostics} == components
        assert {float(row["time"]) for row in diagnostics} == {time}
        for row in diagnostics:
            weights = [float(row[f"w{i}"]) for i in range(3)]
            assert all(0 <= weight <= 1 for weight in weights) and math.isclose(sum(weights), 1.0)
            if scheme == "eno3":
                stencil = int(row["stencil"])
                assert 0 <= stencil < 3 and weights[stencil] == 1
            else:
                assert row["stencil"] == ""
        if scheme == "eno3":
            assert rows != run(eno)
print("ENO-3: консервативная реконструкция. ENO-3 и WENO-5: CSV на конечном времени")

smooth = Path("examples/smooth.yaml").read_text()
smooth_start = smooth.replace("cells: 80", "cells: 20").replace("sample_time: 1.0", "sample_time: 1e-12")
rows = run(smooth_start)
assert len(rows) == 20
phase_width = math.pi / len(rows)
amplitude = 0.2 * math.sin(phase_width) / phase_width
for x, rho, u, p in rows:
    expected_rho = 1.0 + amplitude * math.sin(2.0 * math.pi * (x - 1e-12))
    assert math.isclose(rho, expected_rho, rel_tol=0.0, abs_tol=1e-10)
    assert math.isclose(u, 1.0) and math.isclose(p, 1.0)
print("Гладкая волна: точные средние начального профиля из YAML")

weno_smooth = Path("examples/smooth_rk3_weno5.yaml").read_text()
weno_smooth = weno_smooth.replace("cells: 80", "cells: 20").replace("sample_time: 1.0", "sample_time: 0.02")
weno_cfl = weno_smooth.replace("time_step: weno_smooth", "time_step: cfl")
effective_cfl = 0.4 * (1.0 / 20) ** (2.0 / 3.0)
scaled = run(weno_smooth)
equivalent = run(weno_cfl.replace("cfl: 0.4", f"cfl: {effective_cfl}"))
ordinary = run(weno_cfl)
assert len(scaled) == len(equivalent) == len(ordinary) == 20
for scaled_row, equivalent_row in zip(scaled, equivalent):
    assert all(math.isclose(a, b, rel_tol=0.0, abs_tol=1e-12)
               for a, b in zip(scaled_row, equivalent_row))
assert max(abs(a[1] - b[1]) for a, b in zip(scaled, ordinary)) > 1e-10
print("WENO-5: специальный шаг совпадает с обычным шагом при CFL, умноженном на dx^(2/3)")

for scheme in ("upwind", "lax_friedrichs", "lax_wendroff", "beam_warming",
               "tvd_minmod", "tvd_vanleer", "tvd_superbee", "tvd_mc"):
    config = linear.replace("tvd_minmod", scheme)
    for speed in (-1, 0, 1):
        case = config.replace("speed: -1.0", f"speed: {speed}")
        for cfl in (0.5, 1):
            rows = run(case.replace("cfl: 0.5", f"cfl: {cfl}"))
            assert len(rows) == 100 and math.isclose(sum(q for x, q in rows), 50)
            if cfl == 1 or speed == 0:
                for x, q in rows:
                    expected = float((x - speed * 0.25) % 1 < 0.5)
                    assert abs(q - expected) < 1e-10, (scheme, speed, x, q)
print("Перенос: 8 схем, три скорости, два CFL")

upwind = linear.replace("scheme: tvd_minmod", "scheme: upwind")
first_order = run(upwind)
for reconstruction, start in (
    ("semenov_sequential", "zero"),
    ("semenov_sequential", "minmod"),
    ("semenov_sequential", "vanleer"),
    ("semenov_simultaneous", "minmod"),
):
    config = upwind.replace("  speed:", f"  reconstruction: {reconstruction}\n  semenov_start: {start}\n  speed:")
    rows = run(config)
    values = [q for x, q in rows]
    assert len(values) == 100 and math.isclose(sum(values), 50)
    assert rows != first_order
    variation = sum(abs(a - b) for a, b in zip(values, values[1:] + values[:1]))
    assert variation <= 2.0 + 1e-10
print("Перенос Семёнова: три начальных наклона и одновременный проход")

for speed, pressure, flux, scheme in [(7, 1, "osher", "godunov"), (2, 0.4, "exact", "kolgan")]:
    config = gas.replace("solver: exact", "solver: " + flux).replace("scheme: godunov", "scheme: " + scheme)
    config = config.replace("rho: 1, u: 0, p: 1", f"rho: 1, u: -{speed}, p: {pressure}")
    config = config.replace("rho: 0.125, u: 0, p: 0.1", f"rho: 1, u: {speed}, p: {pressure}")
    config = config.replace("cfl: 0.5", "cfl: 0.9")
    if flux == "osher":
        config = config.replace("sample_time: 0.25", "sample_time: 0.0001")
    rows = run(config)
    assert len(rows) == 100
    for (_, rho, u, p), (_, r, v, pressure) in zip(rows, reversed(rows)):
        assert rho > 0 and p > 0 and abs(rho-r) + abs(u+v) + abs(p-pressure) < 1e-8
print("Симметрия при разрежении и образовании вакуума")

fixed = linear.replace("tvd_minmod", "upwind").replace("type: periodic", "type: open", 1)
fixed = fixed.replace("type: periodic", "type: fixed, state: {q: -2}")
fixed = fixed.replace("sample_time: 0.25", "sample_time: 0.005")
assert math.isclose(run(fixed)[-1][1], -1)
print("Фиксированная правая граница при отрицательной скорости")

cross = Path("examples/cross.yaml").read_text()


def viscosity(case, nu1, nu2):
    return case.replace("nu1: 0.2", f"nu1: {nu1}").replace("nu2: 1.5", f"nu2: {nu2}")


# на первом шаге ускоряется только узел между ячейками с разным давлением
step = cross.replace("cells: 200", "cells: 4").replace("rho: 0.125", "rho: 1")
rows = run(step.replace("sample_time: 0.2", "sample_time: 0.01"))
velocity = 0.01 * (1 - 0.1) / 0.25
assert math.isclose(rows[1][2], velocity / 2)
assert math.isclose(rows[1][0], 0.375 + 0.01 * velocity / 2)

for nu1, nu2 in ((0, 0), (0.2, 0), (0, 1.5), (0.2, 1.5)):
    for energy in ("internal", "total", "weighted"):
        rows = run(viscosity(cross, nu1, nu2).replace("internal", energy))
        assert len(rows) == 200 and all(r > 0 and p > 0 and math.isfinite(x+r+u+p)
                                        for x, r, u, p in rows)
        assert all(a[0] < b[0] for a, b in zip(rows, rows[1:]))
        if nu1 and nu2:
            x, rho, u, p = min(rows, key=lambda row: abs(row[0] - 0.5))
            assert abs(p - 0.30313) < 0.025 and abs(u - 0.92745) < 0.05

# На стенке u_0 = 0. Восстанавливаем узловые скорости из средних по ячейкам.
def closed_energy(rows):
    h = (0.5 + 0.5 * 0.125) / len(rows)
    energy = left = 0.0
    for x, rho, u, p in rows:
        right = 2*u - left
        energy += h * (p / (0.4*rho) + 0.25 * (left**2 + right**2))
        left = right
    assert abs(left) < 1e-10
    return energy


for energy in ("total", "weighted"):
    rows = run(cross.replace("open", "wall").replace("internal", energy))
    assert math.isclose(closed_energy(rows), (0.5 + 0.5 * 0.1) / 0.4, rel_tol=1e-10)

toro3 = cross.replace("p: 1}", "p: 1000}").replace("rho: 0.125, u: 0, p: 0.1", "rho: 1, u: 0, p: 0.01")
toro3 = toro3.replace("sample_time: 0.2", "sample_time: 0.012").replace("mode: profile", "mode: point\n  sample_x: 0.5")
for nu1 in (0, 0.2):
    x, rho, u, p = run(viscosity(toro3, nu1, 1.5))[0]
    assert 0.5 < rho < 0.65 and 18 < u < 21 and 420 < p < 510
print("Крест: Сод, баланс полной энергии на стенках, Торо 3")

cavity = Path("examples/cavity.yaml").read_text().replace("destination: file", "destination: console")
cavity = cavity.replace("nx: 129, ny: 129", "nx: 17, ny: 13").replace("sample_time: 1.0", "sample_time: 0.1")
def check_cavity(rows):
    assert len(rows) == 17 * 13
    for x, y, rho, u, v, p in rows:
        assert rho > 0 and math.isfinite(rho + u + v + p) and math.isclose(p, 400 * rho)
        if x in (0, 1) or y == 0:
            assert u == v == 0
        elif y == 1:
            assert u == 1 and v == 0
    assert rows[11 * 17 + 8][3] > 0

check_cavity(run(cavity))
rk3 = cavity.replace("scheme: maccormack_2d", "scheme: maccormack_2d, integrator: rk3")
rk3_rows = run(rk3)
check_cavity(rk3_rows)

# при той же сетке уменьшаем только шаг по времени
velocities = []
for cfl in (0.4, 0.2, 0.1, 0.05):
    layer = run(rk3.replace("cfl: 0.4", f"cfl: {cfl}"))
    velocities.append([row[3] for row in layer])
errors = [math.dist(a, b) for a, b in zip(velocities, velocities[1:])]
order = math.log2(errors[-2] / errors[-1])
assert 2.8 < order < 3.2, order
print(f"Каверна, порядок RK3 по времени {order:.3f}")

# точное решение Хопфа до разрыва находим вдоль характеристики x - qt
def hopf_exact(x):
    q = 0.5
    for _ in range(10):
        angle = 2 * math.pi * (x - 0.4 * q)
        q -= (q - 0.5 - 0.25 * math.sin(angle)) / (1 + 0.2 * math.pi * math.cos(angle))
    return q


for equation, exact, order in (("linear", lambda x: math.sin(2 * math.pi * x), 1.9),
                               ("hopf", hopf_exact, 1.85)):
    case = Path(f"examples/maccormack_{equation}.yaml").read_text()
    errors = []
    for n in (80, 160, 320):
        rows = run(case.replace("cells: 160", f"cells: {n}"))
        assert len(rows) == n
        assert abs(sum(q for x, q in rows) / n - (0.5 if equation == "hopf" else 0)) < 1e-12
        errors.append(sum(abs(q - sum(exact(x + j/(5*n)) for j in range(-2, 3))/5)
                          for x, q in rows) / n)
    assert math.log2(errors[-2]/errors[-1]) >= order, errors
    if equation == "linear":
        assert errors[1] <= 5.6e-4

mc = Path("examples/maccormack.yaml").read_text()
reference = run(mc.replace("scheme: maccormack, solver: none, kappa: 1, alternate: false",
                           "scheme: none, solver: exact").replace("mode: profile", "mode: profile, points: 2001"))
for kappa in (0, 1):
    rows = run(mc.replace("kappa: 1", f"kappa: {kappa}"))
    assert len(rows) == 200 and all(r > 0 and p > 0 for x, r, u, p in rows)
    error = sum(abs(row[1] - sum(reference[10*i+j][1] for j in range(1, 10, 2))/5)
                for i, row in enumerate(rows)) / 200
    assert (error <= 0.0065 if kappa else error >= 0.02), error
alternating = run(mc.replace("alternate: false", "alternate: true"))
assert alternating != rows and all(r > 0 and p > 0 for x, r, u, p in alternating)
print("Мак-Кормак: перенос, Хопф, Сод с вязкостью и без, чередование разностей")


# те же задачи с параметрами из модульного конфига
catalog = "tasks:" + Path("config.yaml").read_text().split("\ntasks:", 1)[1]


def modular(test, method, grid, time, overrides=""):
    return run(f"""
problem: {{test: {test}}}
method: {{{method}}}
grid: {{{grid}}}
output: {{destination: console, mode: profile, sample_time: {time}}}
{overrides}
{catalog}
""")


assert modular("sod", "scheme: godunov, solver: exact", "cells: 100, cfl: 0.5", 0.25) == run(gas)
assert modular("sod", "scheme: cross", "cfl: 0.5", 0.2) == run(cross)
assert modular("cavity", "scheme: maccormack_2d", "nx: 17, ny: 13", 0.1) == run(cavity)
assert modular("cavity", "scheme: maccormack_2d, integrator: rk3", "nx: 17, ny: 13", 0.1) == rk3_rows
assert modular("hopf", "scheme: maccormack", "cells: 160", 0.4) == run(
    Path("examples/maccormack_hopf.yaml").read_text())

assert modular("lin_sine", "scheme: upwind, speed: -1", "cells: 100", 0.005, """
domain: {discontinuity: 0.5}
initial: {left: {q: 1}, right: {q: 0}}
boundary: {left: {type: open}, right: {type: fixed, state: {q: -2}}}
""") == run(fixed)

wall = gas.replace("rho: 1, u: 0", "rho: 1, u: 0.3") + "boundary: {left: {type: wall}, right: {type: open}}"
assert modular("sod", "scheme: godunov, solver: exact", "cells: 100, cfl: 0.5", 0.25, """
initial: {left: {u: 0.3}}
boundary: {left: {type: wall}}
""") == run(wall)
print("Модульный YAML: газ, крест, перенос, Хопф, каверна и переопределение НУ и ГУ")

with tempfile.TemporaryDirectory() as folder:
    output = Path(folder)
    for index, case in enumerate((gas, linear), 1):
        content = case.replace("destination: console", f"tables: {json.dumps(folder)}, run_id: {index}, destination: console")
        if "destination: file" in case or "destination: console\n" in case:
            content = case.replace("  destination: console", f"  tables: {json.dumps(folder)}\n  run_id: {index}\n  destination: console")
        assert run(content) == run(case)
    with (output / "stats.csv").open() as stream:
        stats = list(csv.DictReader(stream))
    with (output / "solutions.csv").open() as stream:
        points = list(csv.DictReader(stream))
    assert [row["run_id"] for row in stats] == ["1", "2"]
    assert all(int(row["steps"]) > 0 and float(row["cpu_s"]) > 0 for row in stats)
    assert len(points) == 200 and points[0]["rho"] and points[-1]["q"]
    assert all(float(row["x_left"]) < float(row["x"]) < float(row["x_right"]) for row in points)
print("Общие таблицы решений и статистики")

with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / "wrong.yaml"
    for old, new, key in [("cells:", "cels:", "grid.cels"), ("cells: 100", "cells: 0", "grid.cells"),
                          ("cells: 100, ", "", "grid.cells"), ("godunov", "bad", "method.scheme")]:
        path.write_text(periodic.replace(old, new))
        result = subprocess.run([exe, path], capture_output=True, text=True)
        assert result.returncode and key in result.stderr and "Строка" in result.stderr, result.stderr
