#!/bin/bash
cd "$(dirname "$0")" || exit 1
python3 v14/desktop.py
read -r -p "Press Return to close. "
