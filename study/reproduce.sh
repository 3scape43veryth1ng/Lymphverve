#!/usr/bin/env bash
# Run in a new copy, from the Lymphverve project root after npm ci.
set -eu
python3 study/design.py
node study/geometry.js
node study/scan.js
node study/mask-scan.js --all
node study/robust.js
node study/extension.js
python3 study/report.py
python3 study/local.py
python3 study/locations.py
python3 study/compare.py
python3 study/null.py
python3 study/stages.py
python3 study/alignment.py
python3 study/net.py
python3 study/bundle.py
python3 study/positions.py
python3 study/verify.py
python3 study/check_release.py
npm run build:study
