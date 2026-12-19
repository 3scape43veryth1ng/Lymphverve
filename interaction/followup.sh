#!/bin/sh
set -eu
dir="${1:-runs4}"
mkdir -p "$dir"
node --input-type=module -e 'import {second} from "./interaction/arms.js"; for (const k of Object.keys(second))for(let i=42;i<=44;i++)console.log(k,i)' | xargs -P "${JOBS:-3}" -n 2 node interaction/run.js "$dir"
python3 interaction/summary.py "$dir" --followup
