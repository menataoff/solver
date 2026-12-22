#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
build=build/scripts
export PYTHONPATH="$PWD/visualise:$PWD/scripts:$PWD${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

prepare_python() {
    if [[ ! -x .venv/bin/python ]]; then python3 -m venv .venv; fi
    if ! .venv/bin/python -c 'import numpy, pandas, matplotlib, yaml, reportlab' 2>/dev/null; then
        .venv/bin/python -m pip install -r requirements.txt
    fi
}

compile() {
    local target sources
    # запоминаем состав и время изменения исходников после успешной сборки
    sources=$(find CMakeLists.txt src include scripts tests \
        \( -name '*.cpp' -o -name '*.hpp' -o -name '*.h' -o -name CMakeLists.txt \) \
        -printf '%T@ %p\n' | sort)

    if [[ ! -f "$build/Makefile" && ! -f "$build/build.ninja" ]]; then
        cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
    fi

    for target in "$@"; do
        local stamp="$build/$target.sources"
        if [[ -x "$build/$target" && -f "$stamp" && "$(<"$stamp")" == "$sources" ]]; then
            continue
        fi
        cmake --build "$build" --parallel "${JOBS:-4}" --target "$target"
        echo "$sources" > "$stamp"
    done
}

calculate() {
    prepare_python
    compile solver run_all
    (cd "$build" && ctest --output-on-failure)
    .venv/bin/python scripts/series.py "$build/run_all"
}

process() {
    [[ -s build/studies/runs.csv ]] || { echo "Для подготовки таблиц сначала выполните ./run.sh calculate" >&2; exit 1; }
    prepare_python
    MPLBACKEND=Agg .venv/bin/python scripts/postprocess.py
}

case "${1:-all}" in
    all) calculate; process ;;
    calculate) calculate ;;
    reports) process ;;
    test) compile solver; (cd "$build" && ctest --output-on-failure) ;;
    *.yaml|*.yml) compile solver; exec "$build/solver" "$1" ;;
    scripts/*.cpp|tests/*.cpp)
        target="run_$(basename "$1" .cpp)"
        compile "$target"
        exec "$build/$target" "${@:2}" ;;
    *.py) prepare_python; exec .venv/bin/python "$@" ;;
    *) echo "Использование: ./run.sh [all|calculate|reports|test|путь.yaml|scripts/файл.cpp|tests/файл.cpp|файл.py]" >&2; exit 2 ;;
esac
