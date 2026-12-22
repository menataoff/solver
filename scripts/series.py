"""Разворачиваем серии в самостоятельные YAML и запускаем по одному расчёту."""
from itertools import product
from pathlib import Path
import csv
import subprocess
import sys
import yaml

root = Path("build/studies")
catalog = yaml.safe_load(Path("config.yaml").read_text())
tasks = {key.replace("toro_", "toro"): value for key, value in catalog["tasks"].items()}


def method(test, name, flux, energy, kappa, variant):
    if name.startswith("cross_"):
        q = name.split("_")[1]
        return dict(scheme="cross", solver="none", energy=energy,
                    nu1=0.6 if q == "q1" and test == "toro3" else 0.2 if "1" in q else 0,
                    nu2=1.5 if "2" in q else 0)

    if tasks[test]["model"] in ("linear", "hopf"):
        scheme = {"lin_godunov": "upwind", "lin_minmod": "tvd_minmod",
                  "lin_vanleer": "tvd_vanleer"}.get(name, name)
        params = dict(solver=tasks[test]["model"], scheme=scheme, speed=1)
        if name.startswith("semenov_"):
            params.update(scheme="upwind", reconstruction="semenov_simultaneous" if name.endswith("sim")
                          else "semenov_sequential", semenov_start={"semenov_s0": "zero",
                          "semenov_vl": "vanleer"}.get(name, "minmod"))
        return params

    if name.startswith("maccormack"):
        return dict(scheme="maccormack", solver="none", kappa=0 if name.endswith("k0") else kappa,
                    alternate=variant == "alternate")
    if name in ("eno3", "weno5"):
        return dict(scheme="rk3", solver=flux, reconstruction=name,
                    time_step="weno_smooth" if name == "weno5" and test == "smooth"
                    and variant != "fixed_cfl" else "cfl",
                    reconstruction_variables="conservative" if variant == "conservative" else "characteristic")
    if name == "semenov":
        return dict(scheme="kolgan", solver=flux, reconstruction="semenov_sequential")
    return dict(scheme="kolgan" if name == "gk" else name, solver=flux)


def cases():
    for path in sorted(Path("configs/riemann_exact_profiles").glob("*.yaml")):
        yield path.stem, "exact", "reference", yaml.safe_load(path.read_text())
    for directory in ("linear", "gas", "homework"):
        for path in sorted(Path("configs", directory).glob("*.yaml")):
            for series in yaml.safe_load(path.read_text()):
                if series["tests"] == ["recon_sin"]:
                    for n in series["cells"]:
                        yield "recon_sin", "recon", "base", dict(grid=dict(cells=n), output={})
                    continue
                variant = series.get("variant", "base")
                for test, name, n, c, flux, energy, k in product(
                        series["tests"], series["methods"], series["cells"], series["cfl"],
                        series.get("flux", ["hllc"]), series.get("energy", [""]), series.get("kappa", [1])):
                    task = tasks[test]
                    params = method(test, name, flux, energy, k, variant)
                    config = dict(task, method=params, grid=dict(task["grid"], cells=n, cfl=c),
                                  output=dict(task["output"]))
                    if variant == "walls":
                        config["boundary"] = {side: {"type": "wall"} for side in ("left", "right")}
                    yield test, name, variant, config


def calculate(exe):
    root.mkdir(parents=True, exist_ok=True)
    for file in ("stats.csv", "solutions.csv", "runs.csv"):
        (root / file).unlink(missing_ok=True)
    rows = []
    for rid, (test, name, variant, config) in enumerate(cases(), 1):
        params = config.get("method", {})
        stem = f"{rid:04d}_{test}_{name}"
        path = root / (stem + ".yaml")
        output = config["output"]
        output.update(destination="file", file=str(path.with_suffix(".csv")), overwrite=True, mode="profile")
        if name == "exact":
            output["points"] = 80001
        elif name != "recon":
            output.update(tables=str(root), run_id=rid, timing=variant == "timing")
            if name in ("eno3", "weno5") and test.startswith("toro") and config["grid"]["cells"] == 100:
                output["reconstruction_file"] = str(root / (stem + "_faces.csv"))
        path.write_text(yaml.safe_dump(config, sort_keys=False))
        result = subprocess.run([exe, path], capture_output=True, text=True)
        error = ""
        if result.returncode:
            error = result.stderr.strip().splitlines()[-1]
            known = ((test == "toro2" and params["solver"] == "roe" and "состояние газа" in error)
                     or (test == "toro3" and name == "cross_q0" and params["energy"] == "internal" and "Шаг времени" in error)
                     or (variant == "stability" and "Мак-Кормак:" in error))
            if not known:
                raise RuntimeError(f"{path} — {result.stderr}")
        print(stem, error, flush=True)
        rows.append(dict(run_id=rid, test=test, scheme=name, variant=variant, stem=stem,
                         kappa=params.get("kappa"), energy=params.get("energy"), nu1=params.get("nu1"),
                         nu2=params.get("nu2"), requested_cfl=config["grid"].get("cfl"), requested_flux=params.get("solver"), error=error))
    with (root / "runs.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    calculate(sys.argv[1])
