"""Run from repository root. Four independent processes use about four CPU cores."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys, os, subprocess, itertools

pair = [301, 302]
native = [
    ("native", f, f, m, "base", 420 if f == m else 360)
    for f, m in itertools.product(pair, pair)
]
main = [
    ("fixed", f, p, m, "base", 360) for m, f, p in itertools.product(pair, pair, pair)
]
extra = [
    ("fixed", f, p, m, "base", 360) for m, f, p in itertools.product([303], pair, pair)
]
checks = [
    ("fixed", f, 301, 301, c, 360)
    for c in ["staticFlow", "weakFeedback", "locked", "noTaxis"]
    for f in pair
]
rewire = [
    ("fixed", f, 301, 301, "rewire" + str(j), 360)
    for f, j in itertools.product(pair, pair)
]
sets = {
    "native": native,
    "main": main,
    "checks": checks,
    "extra": extra,
    "rewire": rewire,
}


def run(d):
    folder = Path("study/raw") / "-".join(map(str, d[:-1]))
    if (folder / (str(d[-1]) + ".json.gz")).exists():
        print("found", folder, flush=True)
        return
    folder.mkdir(exist_ok=True, parents=True)
    with (folder / "run.log").open("w") as file:
        subprocess.run(["node", "study/run.js", *map(str, d)], stdout=file, check=True)
    print("finished", folder, flush=True)


if __name__ == "__main__":
    tasks = sum([sets[k] for k in sys.argv[1:] or sets], [])
    with ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", 4))) as pool:
        list(pool.map(run, tasks))
