#!/bin/sh
set -eu
out="${1:-runs}"
mkdir -p "$out"
node --input-type=module -e 'import {arms} from "./follicle/arms.js";for(let seed=42;seed<=46;seed++) for(let key of Object.keys(arms)) console.log(key,seed)' | xargs -n2 -P "${JOBS:-3}" node follicle/run.js "$out"
