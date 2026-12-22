#!/usr/bin/env bash
set -eu
exec "$(dirname "$0")/run.sh" "${1:-visualise/visualise.py}" "${@:2}"
