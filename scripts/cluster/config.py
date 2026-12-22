"""Копия YAML с путями вывода для одного задания Slurm."""
import sys
from pathlib import Path
import yaml

source, folder = map(Path, sys.argv[1:])
config = yaml.safe_load(source.read_text())
output = config.setdefault("output", {})
output.update(destination="file", file=str(folder / "solution.csv"))
if output.get("tables"):
    output["tables"] = str(folder)
if output.get("reconstruction_file"):
    output["reconstruction_file"] = str(folder / "faces.csv")

target = folder / "run.yaml"
if target.resolve() == source.resolve():
    raise SystemExit("Выберите отдельную папку для результатов")
target.write_text(yaml.safe_dump(config, sort_keys=False, allow_unicode=True))
