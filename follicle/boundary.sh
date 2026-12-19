#!/bin/sh
set -eu
out="${1:-runs}"
mkdir -p "$out"
for k in noPressure noTraffic noSink combined;do for i in 42 43 44 45 46;do echo "$k" "$i";done;done | xargs -n2 -P "${JOBS:-3}" node follicle/confirm.js "$out"
node --input-type=module -e 'import fs from "node:fs";import {asCSV} from "./follicle/io.js";import {boundaries} from "./follicle/arms.js";let lines=[],cent=[];for(const k of Object.keys(boundaries))for(let i=42;i<=46;i++){let name=process.argv[1]+"/"+k+"-"+i;const [h,...v]=fs.readFileSync(name+".check","utf8").split("\n");if(!lines.length)lines.push(h);lines.push(...v);cent.push(...JSON.parse(fs.readFileSync(name+".centers","utf8")))}fs.writeFileSync("follicle/examples/boundary.csv",lines.join("\n"));fs.writeFileSync("follicle/examples/boundary_centers.csv",cent.length?asCSV(cent):fs.readFileSync("follicle/examples/centers.csv","utf8").split("\n")[0])' "$out"
