#!/usr/bin/env bash
#SBATCH --job-name=solver
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=solver-%j.log
set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
if [[ $# != 2 ]]; then
    echo "Использование: sbatch slurm.sh config.yaml results/sod" >&2
    exit 1
fi

config=$1
out=$2
mkdir -p "$out"
exec > "$out/run.log" 2>&1

# меняем только пути вывода в копии конфига
python3 - "$config" "$out" <<'PY'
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
PY

export JOBS=1
./run.sh "$out/run.yaml"
