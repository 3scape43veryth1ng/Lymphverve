#!/bin/bash
cd "$(dirname "$0")" || exit 1
python3 v18/desktop.py
read -r -p "Press Return to close. "
