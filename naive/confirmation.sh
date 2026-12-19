#!/bin/sh
set -eu
dir="${1:-new-seeds}"
mkdir -p "$dir"
for arm in m_rest m_high; do
 for seed in 201 202 203 204 205 206; do printf '%s %s\n' "$arm" "$seed"; done
done | xargs -P "${JOBS:-3}" -n2 node naive/run.js "$dir"
