#!/usr/bin/env bash
#SBATCH --job-name=solver
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=solver-%j.log
set -euo pipefail

# запускать из корня проекта
export JOBS=1
export MPLBACKEND=Agg

# ./slurm.sh cavity — расчёт двух вариантов, затем отрисовка
if [[ ${1:-} == cavity ]]; then
    mkdir -p zachet
    folder=$(mktemp -d zachet/cavity-XXXXXX)
    echo "Результаты в $folder"
    job=$(sbatch --parsable --job-name=cavity --output="$folder/calculate.log" slurm.sh calculate "$folder")
    echo "Расчёт — ${job%%;*}"
    sbatch --dependency=afterok:"${job%%;*}" --kill-on-invalid-dep=yes \
           --job-name=plots --output="$folder/plots.log" slurm.sh plots "$folder"
    exit
fi

# пути меняем в копии конфига, исходный файл остаётся прежним
calculate() {
    mkdir -p "$2"
    python3 scripts/cluster/config.py "$1" "$2"
    ./run.sh "$2/run.yaml" > "$2/run.log" 2>&1
}

case "${1:-}" in
    calculate)
        calculate for_zachet/usual/cavity.yaml "$2/usual"
        calculate for_zachet/rk3/cavity.yaml "$2/rk3"
        ;;
    plots)
        ./run.sh visualise/cavity.py "$2/usual/solution.csv" "$2/rk3/solution.csv"
        ;;
    *.yaml|*.yml)
        name=$(basename "$1")
        calculate "$1" "${2:-results/${name%.*}}"
        ;;
    scripts/*.cpp|tests/*.cpp)
        name=$(basename "$1" .cpp)
        out=${2:-results/$name}
        mkdir -p "$out"
        ./run.sh "$1" "${@:3}" > "$out/run.log" 2>&1
        ;;
    *)
        echo "Обе каверны и GIF: ./slurm.sh cavity"
        echo "Один расчёт: sbatch slurm.sh config.yaml results/sod"
        echo "Тест: sbatch slurm.sh tests/hll_vs_riemann.cpp results/speed"
        exit 1
        ;;
esac
