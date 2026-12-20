"""Запуск из корня проекта: python3 tests/check_solver.py build/solver"""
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
    lines = result.stdout.split("# t=")[-1].splitlines()
    return [list(map(float, row.split(","))) for row in lines[2:]]


for scheme in ("godunov", "kolgan", "gkr"):
    for flux in ("exact", "hll", "hllc", "roe", "osher"):
        config = gas.replace("scheme: godunov", "scheme: " + scheme).replace("solver: exact", "solver: " + flux)
        rows = run(config)
        assert len(rows) == 100
        assert all(rho > 0 and p > 0 and math.isfinite(u + rho + p) for x, rho, u, p in rows)
        assert 0.25 < rows[50][3] < 0.4, (scheme, flux, rows[50])
print("Сод: 15 сочетаний схем и потоков")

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
