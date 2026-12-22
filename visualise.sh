#!/usr/bin/env bash
set -eu

root=$(cd "$(dirname "$0")" && pwd)
script=${1:-"$root/visualise/visualise.py"}
[[ "$script" = /* ]] || script="$PWD/$script"
cd "$root"

python=python3
if [[ -x .venv/bin/python ]]; then
    python=.venv/bin/python
fi

export PYTHONPATH="$root/visualise:$root${PYTHONPATH:+:$PYTHONPATH}"
exec "$python" "$script" "${@:2}"
