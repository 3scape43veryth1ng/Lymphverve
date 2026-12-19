#!/bin/sh
set -eu
dir="${1:-naive-runs}"
mkdir -p "$dir"
node --input-type=module -e 'import {arms,seeds} from "./naive/design.js";for(const arm of Object.keys(arms))for(const seed of seeds)console.log(arm,seed)' | xargs -P "${JOBS:-3}" -n2 node naive/run.js "$dir"
