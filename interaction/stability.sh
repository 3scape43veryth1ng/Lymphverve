#!/bin/sh
set -eu
dir="${1:-runs4}"
mkdir -p "$dir"
for seed in 42 43 44; do
 node interaction/run.js "$dir" shortBond "$seed"
done
node --input-type=module -e 'import fs from "node:fs";import {asCSV} from "./interaction/io.js";let data=[42,43,44].map(i=>JSON.parse(fs.readFileSync(process.argv[1]+"/shortBond-"+i+".json","utf8")));for(const [n,v] of Object.entries({short:data.flatMap(r=>r.rows),short_pairs:data.flatMap(r=>r.pairs)}))fs.writeFileSync("interaction/runs/"+n+".csv",asCSV(v))' "$dir"
