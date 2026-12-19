"""Exercise the standalone v10 file with network access disabled."""

import json
import shutil
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

with sync_playwright() as pw:
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("v10/local/screens")
    out.mkdir(exist_ok=True, parents=True)
    b = pw.chromium.launch(
        executable_path=shutil.which("chromium"), args=["--disable-dev-shm-usage"]
    )
    p = b.new_page(viewport={"width": 1440, "height": 935}, accept_downloads=True)
    p.context.set_offline(True)
    errors = []
    p.on("pageerror", lambda e: errors.append(e.stack))
    p.set_default_timeout(60000)
    p.set_content(Path("Lymphverve-Network.html").read_text(encoding="utf-8"))
    try:
        p.wait_for_function(
            "document.querySelector('#field10').options.length > 1 || document.querySelector('#busy8').innerText.includes('stopped')"
        )
        p.wait_for_function(
            "document.querySelector('#clock8').textContent >= '00:00:20'"
        )
        p.click("#go8")
        p.wait_for_function(
            "document.querySelector('#live8').innerText.includes('Paused')"
        )
        print("3D", p.inner_text("#overview10"), flush=True)
        p.screenshot(path=out / "3d.png")
        assert p.inner_text("#credit10") == "Hyeonjun Jeon (KAIST)"
        p.click("#credit10")
        assert "Lymphverve was created by Hyeonjun Jeon (KAIST)." in p.inner_text(
            "#about10"
        )
        p.click("#about10 button")
        p.click("#out8")
        with p.expect_download() as png:
            p.locator("#exportOptions8 button").filter(has_text="3D view PNG").click()
        assert png.value.path().read_bytes().startswith(b"\x89PNG")
        p.click("#close8")
        p.select_option("#field10", "IFNG")
        p.check("#layer8lec")
        p.screenshot(path=out / "ifng.png")
        p.click("#open10")
        p.wait_for_selector("#trace10 tbody tr")
        if p.evaluate("!!JSON.parse(document.querySelector('#model10').textContent)"):
            p.wait_for_selector("#pred10 tbody tr")
            p.fill("#gene10", "Cd3d")
            p.wait_for_selector("#pred10 tbody tr")
        print(p.inner_text("#context10"), p.inner_text("#fit10"), flush=True)
        p.screenshot(path=out / "network.png")
        if p.locator("#pairs10").is_visible():
            assert p.locator("#before10 option").count() >= 2
            p.select_option("#after10", "302-301-301")
            p.locator("#pairs10").screenshot(path=out / "pairs.png")
            first = json.loads(p.text_content("#seeds10"))["rows"]
            row = next(r for r in first if r["F"] == r["M"] == r["P"] == 301)
            assert p.inner_text("#hexCount0") == str(row["tissue"]) + " min"
            p.select_option("#region10", "all")
            assert p.inner_text("#hexCount0") == str(row["all"]) + " min"
            p.locator("#hour10").press("Home")
            assert p.inner_text("#hexCount0") == "0 min"
        p.select_option("#target10", "LEC")
        p.wait_for_function(
            "document.querySelector('#which10').innerText.includes('LEC')"
        )
        assert "IFNG" in p.inner_text("#trace10")
        with p.expect_download() as dl:
            p.click("#download10")
        report = json.loads(dl.value.path().read_text(encoding="utf-8-sig"))
        assert "Hyeonjun Jeon (KAIST)" in report["credit"]
        assert report["trace"]["type"] == "LEC" and len(report["lec"]) > 0
        p.locator("#net10 details summary").click()
        p.set_input_files("#file10", "v10/examples/extension.json")
        p.wait_for_function(
            "document.querySelector('#files10').innerText.includes('extension')"
        )
        p.select_option("#frc10", "302")
        p.select_option("#space10", "pbs")
        p.click("#run10")
        p.wait_for_function(
            "document.querySelector('#overview10').innerText.includes('PBS') && !document.querySelector('#busy8').hidden===false && Array.from(document.querySelector('#field10').options).some(o=>o.value==='TestCue')"
        )
        p.click("#slice8")
        p.wait_for_selector("#slice:not([hidden])")
        p.wait_for_timeout(900)
        p.screenshot(path=out / "slice.png")
        for pane in ["0", "1"]:
            text = p.inner_text("#foot" + pane)
            print("slice", pane, text[:100], flush=True)
            assert text and "No hexagons" not in text
        p.click("#hexOut")
        with p.expect_download() as svg:
            p.locator("#outOptions button").filter(has_text="Vector SVG").first.click()
        assert (
            "Lymphverve was created by Hyeonjun Jeon (KAIST)."
            in svg.value.path().read_text(encoding="utf8")
        )
        p.click("#closeOut")
        for tab in ["sources", "molecular"]:
            p.click("[data-tab=" + tab + "]")
            p.wait_for_selector("#" + tab + ":not([hidden])")
            p.screenshot(path=out / (tab + ".png"))
        p.click("[data-tab=net10]")
        p.fill("#find10", "testcue")
        assert "TestCue" in p.inner_text("#audit10")
        p.set_viewport_size({"width": 390, "height": 844})
        p.screenshot(path=out / "mobile.png")
        assert p.evaluate("document.documentElement.scrollWidth<=window.innerWidth+1")
        p.click("[data-tab=organ]")
        p.screenshot(path=out / "mobile3d.png")
        assert not errors, errors
        print("network offline OK", flush=True)
    except Exception:
        print(errors, p.inner_text("#busy8"), p.inner_text("#error10"), flush=True)
        p.screenshot(path=out / "error.png")
        raise
    finally:
        b.close()
