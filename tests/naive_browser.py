"""End-to-end: operate the single-file simulator while offline."""

from playwright.sync_api import sync_playwright
from pathlib import Path
import shutil, csv, json, sys

out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("naive-browser-tests")
out.mkdir(exist_ok=True, parents=True)
with sync_playwright() as pw:
    b = pw.chromium.launch(
        executable_path=shutil.which("chromium"),
        args=["--disable-dev-shm-usage", "--no-sandbox"],
    )
    p = b.new_page(viewport={"width": 1440, "height": 920})
    errors = []
    p.on("pageerror", lambda e: errors.append(str(e)))
    p.context.set_offline(True)
    p.set_default_timeout(45000)
    p.set_content(Path("Lymphverve-Naive.html").read_text())

    def shot(k):
        p.wait_for_timeout(160)
        p.screenshot(path=str(out / (k + ".png")))

    def hit(s):
        p.locator(s).click()

    def wait(s):
        p.wait_for_function(s, timeout=180000)

    def save(s, n):
        with p.expect_download() as d:
            hit(s)
        d.value.save_as(out / n)

    def time(t):
        wait("document.querySelector('#time').innerText==='" + t + "'")

    try:
        p.wait_for_selector("#busy", state="hidden")
        shot("start")
        hit("#step")
        time("00:01")
        hit("#plus")
        hit("#reset")
        hit("#showFlow")
        hit("#showFlow")
        hit("#study")
        assert "새 시드" in p.inner_text("#studyBody")
        shot("study")
        for n in [1, 2]:
            hit('[data-tab="' + str(n) + '"]')
            assert "undefined" not in p.inner_text("#studyBody")
        p.select_option("#which", "")
        hit("#close")
        hit("#method")
        shot("refs")
        hit("#close")
        for i in [1, 2, 3, 4, 0]:
            hit('[data-mode="' + str(i) + '"]')
        p.select_option("#speed", "12")
        hit("#pre")
        time("04:00")
        shot("4h")
        print("pre", p.inner_text("#persist"), p.inner_text("#excess"), flush=True)
        hit("#assay")
        shot("assay")
        hit("#close")
        hit("#export")
        save('[data-save="history"]', "rest.csv")
        save("#endCSV", "all.csv")
        save("#holdCSV", "followup.csv")
        assert len((out / "followup.csv").read_text().splitlines()) == 25
        hit("#close")
        p.select_option("#arm", "pulse")
        hit("#restart")
        p.wait_for_selector("#busy", state="hidden")
        hit("#finish")
        time("10:00")
        hit('[data-mode="4"]')
        shot("final")
        print(p.inner_text("#response"), flush=True)
        hit("#responders")
        hit("[data-focus] >> nth=0")
        p.wait_for_selector("#moreCell")
        shot("cell")
        hit("#moreCell")
        shot("details")
        hit("#close")
        hit("#export")
        for k in ["history", "cells", "network", "pairs", "centers"]:
            save('[data-save="' + k + '"]', k + ".csv")
        save("#json", "run.json")
        save("#png", "view.png")
        hit("#close")
        for w, h in [(1366, 768), (980, 780), (390, 844)]:
            p.set_viewport_size({"width": w, "height": h})
            shot("width" + str(w))
            assert p.evaluate("document.documentElement.scrollWidth<=innerWidth")
        hit("#study")
        shot("phoneStudy")
        hit("#close")
        assert not errors, errors

        def rows(name):
            return list(csv.DictReader((out / name).open(encoding="utf-8-sig")))

        pre = rows("rest.csv")
        post = rows("history.csv")
        assert len(pre) == 25 and len(post) == 61
        assert pre == post[:25]
        assert all(float(o["activeB"]) == 0 and float(o["activeT"]) == 0 for o in pre)
        assert int(post[-1]["bonds"]) == len(rows("pairs.csv"))
        expected = next(
            r for r in rows("all.csv") if r["arm"] == "m_pulse" and r["seed"] == "42"
        )
        for k in [
            "activeT",
            "activeB",
            "bonds",
            "tfh",
            "effT",
            "plasma",
            "gcB",
            "persistent",
            "entered",
            "left",
        ]:
            assert int(post[-1][k]) == int(expected[k]), (k, post[-1][k], expected[k])
        assert len(rows("all.csv")) == len(
            list(
                csv.DictReader(Path("naive/results/end.csv").open(encoding="utf-8-sig"))
            )
        )
        print(
            "Offline worker and browser UI, matched baseline, terminal counts and export checks passed"
        )
    except Exception:
        print(errors, p.locator("#busy").text_content(), flush=True)
        shot("failed")
        raise
    finally:
        b.close()
