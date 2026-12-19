"""Offline Chromium regression. Run from the source root with Playwright installed."""

import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from playwright.sync_api import sync_playwright


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    errors = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(
            executable_path=shutil.which("chromium"),
            args=["--no-sandbox", "--disable-dev-shm-usage"],
        )
        page = browser.new_page(viewport={"width": 1440, "height": 900})
        page.on("pageerror", lambda e: (errors.append(str(e)), print(e)))
        page.context.set_offline(True)
        page.set_default_timeout(18000)
        page.set_content(Path("Lymphverve-Interactions.html").read_text())

        def click(q):
            page.locator(q).click()

        def shot(k):
            page.wait_for_timeout(220)
            page.screenshot(path=str(out / (k + ".png")))

        def close():
            click("#close")
            page.wait_for_timeout(90)

        def pick(q, x):
            page.locator(q).select_option(str(x))

        def save(k):
            with page.expect_download() as file:
                click("#" + k)
            file.value.save_as(out / k)
            if k != "png" and k not in ["json", "pairSetup"]:
                rows = list(
                    csv.reader((out / k).read_text(encoding="utf-8-sig").splitlines())
                )
                assert len(rows) > 1 and len(set(map(len, rows))) == 1, k

        def tab(n):
            page.locator(".dlgTabs button").nth(n).click()

        try:
            page.wait_for_timeout(1400)
            shot("desktop")
            click("#play")
            assert page.locator("#state").inner_text() == "일시 정지"
            click("#quick")
            assert page.locator("[data-hit]").count() > 0
            shot("live")
            save("dlContacts")
            page.locator("[data-hit]").first.click()
            click("#pairBtn")
            click("#partner")
            click("#home")
            click("#restart")
            click("#step")
            page.locator("#r_cd40").press("ArrowLeft")
            click("#step")
            click("#step")
            click("#next")
            click("#prev")
            click("#target")
            click("#home")
            click("#sigInfo")
            click("#protLink")
            pick("#which", 2)
            click("#molPlay")
            close()
            click("#allGene")
            click('#body [data-g="1"]')
            for k in [0, 1, 2, 3, 4, 5, 6]:
                click('[data-m="' + str(k) + '"]')
                if k in [1, 2, 3, 4]:
                    sel = "#fieldKey select"
                    for v in range(page.locator(sel + " option").count()):
                        pick(sel, v)
                        page.wait_for_timeout(45)
                if k in [1, 4, 5]:
                    shot("mode" + str(k))
            shot("stromal")
            click("#scanShow")
            click("#showStudy")
            shot("initialStudy")
            close()
            click("#mechanics")
            shot("mechanics")
            click("#audit")
            page.wait_for_selector("#condCSV")
            shot("null")
            save("condCSV")
            save("nullCSV")
            click("#localMap")
            click('[data-m="0"]')
            click("#save")
            for key in ["snap", "gridCSV", "hist", "track", "edgeCSV", "json", "png"]:
                save(key)
            close()
            assert json.loads((out / "json").read_text())["events"] == [[2, "cd40", 0]]
            subprocess.run(
                ["node", "interaction/replay.js", str(out / "json"), str(out)],
                check=True,
            )
            assert (out / "replay-cells.csv").read_text() == (out / "snap").read_text(
                encoding="utf-8-sig"
            )
            rows = list(
                csv.DictReader(
                    (out / "snap").read_text(encoding="utf-8-sig").splitlines()
                )
            )
            cell = next(r for r in rows if r["type"] == "FRC")
            click("#find")
            page.locator("#lookupId").fill(cell["id"])
            click("#lookup button")
            click("#allGene")
            assert page.locator("#body [data-g]").count() == 10
            close()
            click("#home")
            click("[data-tab=data]")
            assert page.locator("details").count() == 14
            shot("evidence")
            save("newMarkers")
            save("regions4")
            save("adjacent")
            tab(6)
            assert page.locator("details").count() == 7
            shot("rodda")
            save("getGeom")
            tab(0)
            assert page.locator("details").count() == 14
            shot("research")
            tab(1)
            tab(3)
            tab(4)
            pick("#layer", 1)
            pick("#what", 15)
            page.locator("#tissue").click()
            assert "undefined" not in page.locator("#spot").text_content()
            tab(5)
            page.locator("#cloud").set_input_files(
                {
                    "name": "sample.csv",
                    "mimeType": "text/csv",
                    "buffer": (out / "snap").read_bytes(),
                }
            )
            page.wait_for_selector("#refCSV")
            shot("external")
            save("refCSV")
            close()
            click("[data-tab=compare]")
            shot("comparison")
            click("#distExamples")
            save("labEnd")
            save("labSeries")
            save("labPairs")
            shot("tbc")
            tab(2)
            shot("lvc")
            tab(3)
            tab(4)
            tab(5)
            shot("sensitivity")
            save("legacy")
            save("extraEnd")
            save("extraEvents")
            tab(6)
            assert "NaN" not in page.locator("#labBody").inner_html()
            assert page.locator("#labBody polyline").count() == 2
            shot("stability")
            pick("#bondVar", 1)
            save("briefDl")
            save("shortLog")
            close()
            click("[data-tab=compare]")
            for i in range(14):
                pick("#preset", i)
                pick("#metric", 6 if i == 3 else 0)
                assert "NaN" not in page.locator("#results").inner_text()
            for i in range(page.locator("#metric option").count()):
                pick("#metric", i)
                assert page.locator("#results svg").count() == 1
            pick("#duration", 60)
            pick("#rep", 1)
            click("#pairRun")
            page.wait_for_function(
                "()=>document.querySelector('#preset').value==='14'", timeout=45000
            )
            save("pairSetup")
            save("pairCSV")
            close()
            subprocess.run(
                ["node", "interaction/paired.js", str(out / "pairSetup"), str(out)],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            lines = (out / "paired.csv").read_text().splitlines()
            assert len(lines) == 15
            assert [row.split(",")[:11] for row in lines] == [
                row.split(",")[:11]
                for row in (out / "pairCSV")
                .read_text(encoding="utf-8-sig")
                .splitlines()
            ]
            click("#advanced")
            page.locator("#countN").fill("700")
            click("#newrun button.primary")
            click("#info")
            click("#modelHelp")
            close()
            click("[data-tab=data]")
            tab(2)
            page.locator("#file").set_input_files(
                {
                    "name": "test.csv",
                    "mimeType": "text/csv",
                    "buffer": (out / "snap").read_bytes(),
                }
            )
            click("#apply")
            page.wait_for_timeout(340)
            click("#play")
            assert page.locator("#modelDetail").text_content() == "사용자 좌표"
            click('[data-m="7"]')
            for w, h in [(1366, 768), (1024, 800), (390, 844)]:
                page.set_viewport_size({"width": w, "height": h})
                shot(str(w))
                assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
            click("[data-tab=study]")
            shot("phoneStudy")
            page.locator("[data-run]").first.click()
            click("#play")
            click("#mobileR")
            click("#mechanics")
            click("#audit")
            page.wait_for_selector("#condCSV")
            shot("phoneNull")
            close()
            click("[data-tab=compare]")
            shot("phoneComparison")
            close()
            assert not errors, errors
            print(
                "offline desktop, mobile, comparisons, file exports, reload and replay passed"
            )
        except Exception:
            shot("failed")
            raise
        finally:
            browser.close()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(sys.argv[1] if len(sys.argv) > 1 else tmp))
