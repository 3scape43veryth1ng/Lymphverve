#!/bin/sh
set -eu
out="${1:-runs}"
mkdir -p "$out"
for k in weakTNF gain4Weak spreadExtra;do for i in 42 43 44 45 46;do echo "$k" "$i";done;done | xargs -n2 -P "${JOBS:-3}" node follicle/confirm.js "$out"
node --input-type=module -e 'import fs from "node:fs";let lines=[];for(const k of ["weakTNF","gain4Weak","spreadExtra"])for(let i=42;i<=46;i++){const [h,...v]=fs.readFileSync(process.argv[1]+"/"+k+"-"+i+".check","utf8").split("\n");if(!lines.length)lines.push(h);lines.push(...v)}fs.writeFileSync("follicle/examples/followup.csv",lines.join("\n"))' "$out"
