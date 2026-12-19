"""Exercise the recirculation tab without a network or a recorded data dependency."""

import json
import shutil
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".cache/v12/test-ui")
out.mkdir(parents=True, exist_ok=True)
with sync_playwright() as pw:
    browser = pw.chromium.launch(
        executable_path=shutil.which("chromium"), args=["--disable-dev-shm-usage"]
    )
    p = browser.new_page(viewport={"width": 1460, "height": 948}, accept_downloads=True)
    p.set_default_timeout(120000)
    errors = []
    p.on("pageerror", lambda e: errors.append(e.stack))
    p.context.set_offline(True)
    p.set_content(Path("Lymphverve-Network.html").read_text(encoding="utf-8"))
    try:
        p.wait_for_function(
            "document.querySelector('#overview10').textContent.includes('Anatomical start')"
        )
        p.click("[data-tab=turn12]")
        if p.is_visible("#cohort12"):
            p.wait_for_function(
                "document.querySelector('#hour12').textContent==='168 h'"
            )
            assert p.locator("#cohortTable12 tbody tr").count() == 8
            p.screenshot(path=out / "rest.png", full_page=True)
            p.select_option("#archiveSelect12", "pulse-303-0")
            p.wait_for_function(
                "document.querySelector('#hour12').textContent==='36 h'"
            )
            assert p.locator("#charts12 svg").count() == 3
            p.select_option("#arm12", "mixed")
            assert p.locator("#cohortTable12 tbody tr").count() == 4
            p.screenshot(path=out / "pulse.png", full_page=True)
            p.select_option("#color12", "1")
            p.check("#slice12")
            p.locator("#time12").press("Home")
            assert p.inner_text("#hour12") == "0 h"
            p.click("#play12")
            p.wait_for_function("document.querySelector('#hour12').textContent!=='0 h'")
            p.click("#play12")
            p.uncheck("#slice12")
            p.select_option("#color12", "-1")
        p.click("#reset12")
        p.select_option("#hours12", "1")
        p.select_option("#f12", "304")
        p.select_option("#pattern12", "mixed")
        p.click("#run12")
        p.wait_for_function("!document.querySelector('#run12').disabled")
        assert "Completed" in p.inner_text("#status12"), p.inner_text("#status12")
        assert "304" in p.inner_text("#title12")
        assert p.locator("#view12").bounding_box()["height"] >= 390
        assert (
            p.locator(".app12").evaluate("el => getComputedStyle(el).display") == "grid"
        )
        assert p.locator("#genes12 .gene12").count() == 16
        assert p.locator("#markers13 span").count() == 30
        assert p.locator("#estimates13 tbody tr").count() > 20
        assert p.locator("#journeys13 tbody tr").count() == 2
        for key in ["-2", "-3", "-4", "-5", "-6", "-7", "12", "-1"]:
            p.select_option("#color12", key)
        assert p.inner_text("#hour12") == "1 h"
        assert p.inner_text("#sectionHour12") == "1 h"
        assert p.locator("#sectionNow12").is_visible()
        with p.expect_download() as response:
            p.click("#json12")
        session = json.loads(response.value.path().read_text())
        assert len(session["rows"]) == 7
        assert session["snapshots"][-1]["minute"] == 60
        assert session["version"] == 13 and session["cfg"]["nodes"] == 8
        assert session["cfg"]["early"] == 1
        assert session["tracking"]["arrivals"]
        assert p.is_visible("#path13")
        with p.expect_download() as response:
            p.click("#savePath13")
        assert "pseudotime" in response.value.path().read_text()
        assert session["tracking"]["stats"]["CD4"]["offered"] > 0
        assert session["credit"].endswith("(KAIST).")
        with p.expect_download() as response:
            p.click("#export12")
        assert "returnedT" in response.value.path().read_text()
        p.screenshot(path=out / "custom.png", full_page=True)
        p.set_viewport_size({"width": 390, "height": 844})
        assert p.evaluate("document.documentElement.scrollWidth<=innerWidth+1")
        p.screenshot(path=out / "mobile.png", full_page=True)
        p.set_viewport_size({"width": 1460, "height": 948})
        p.select_option("#method13", "legacy")
        p.click("#run12")
        p.wait_for_function("!document.querySelector('#run12').disabled")
        assert "Completed" in p.inner_text("#status12")
        assert p.locator("#genes12 .gene12").count() == 8
        assert not p.is_visible("#stats13")
        p.click("#fine12")
        assert p.is_visible("#canvas8")
        assert not errors, errors
        print("Offline recording, controls and exports OK")
    finally:
        if errors:
            print(errors[:3])
        p.screenshot(path=out / "end.png")
        browser.close()
