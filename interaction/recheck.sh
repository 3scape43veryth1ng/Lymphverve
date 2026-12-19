#!/bin/sh
set -eu
dir="${1:-runs4}"
mkdir -p "$dir"
node --input-type=module -e 'import {arms,second} from "./interaction/arms.js"; for (const k of Object.keys({...arms,...second}))for(let i=42;i<=44;i++)console.log(k,i)' | xargs -P "${JOBS:-3}" -n 2 node interaction/run.js "$dir"
if [ "${LEGACY_TIE:-0}" = 1 ]; then
  python3 interaction/audit.py "$dir"
else
  python3 interaction/summary.py "$dir"
  python3 interaction/summary.py "$dir" --followup
fi
