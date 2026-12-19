#!/bin/sh
set -eu
out="${1:-runs}"
mkdir -p "$out"
for k in v2 atlas gain4;do for i in 101 102 103 104 105;do echo "$k" "$i";done;done | xargs -n2 -P "${JOBS:-3}" node follicle/confirm.js "$out"
node --input-type=module -e 'import fs from "node:fs";let lines=[];for(const k of ["v2","atlas","gain4"])for(let i=101;i<=105;i++){const [h,...v]=fs.readFileSync(process.argv[1]+"/"+k+"-"+i+".check","utf8").split("\n");if(!lines.length)lines.push(h);lines.push(...v)}fs.writeFileSync("follicle/examples/check.csv",lines.join("\n"))' "$out"
