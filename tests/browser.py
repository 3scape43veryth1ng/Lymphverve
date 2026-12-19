"""Verify inline HTML without a network connection. Run from the package root."""

import tempfile
from pathlib import Path
from playwright.sync_api import sync_playwright
import shutil
import sys

document = Path(sys.argv[1] if len(sys.argv) > 1 else "index.html")
with sync_playwright() as pw:
    browser = pw.chromium.launch(
        executable_path=shutil.which("chromium"), args=["--disable-dev-shm-usage"]
    )
    page = browser.new_page(viewport={"width": 1440, "height": 900})
    errors = []
    requests = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on("request", lambda req: requests.append(req.url[:80]))
    page.context.set_offline(True)
    page.set_content(document.read_text(encoding="utf-8"))
    page.wait_for_function("document.getElementById('time').textContent!=='00:00:00'")
    page.locator("#play").click()
    page.locator("#step").click()
    page.locator('#modes [data-m="3"]').click()
    page.wait_for_timeout(200)
    page.locator("#fieldKey select").select_option("26")
    page.locator('#modes [data-m="0"]').click()
    page.locator("#save").click()
    with tempfile.TemporaryDirectory() as temp:
        for item in ["gridCSV", "track", "snap", "json", "hist", "png"]:
            with page.expect_download() as downloaded:
                page.locator("#" + item).click()
            saved = Path(temp) / item
            downloaded.value.save_as(saved)
            assert saved.stat().st_size > 20
            if item == "gridCSV":
                assert len(saved.read_text().splitlines()) == 2018
    page.locator("#close").click()
    page.locator("[data-tab=data]").click()
    page.locator("#layer").select_option("1")
    page.locator("#what").select_option("9")
    page.locator("#tissue").click()
    page.locator("#close").click()
    page.locator("[data-tab=compare]").click()
    page.locator("#preset").select_option("1")
    assert "40.12" in page.locator("#results").inner_text()
    page.locator("#close").click()
    page.locator("#protein").click()
    page.locator("#which").select_option("2")
    page.wait_for_function("parseFloat(document.getElementById('rms').textContent)>0")
    page.locator("#close").click()
    for w, h in [(1366, 768), (1024, 800), (390, 844)]:
        page.set_viewport_size({"width": w, "height": h})
        page.wait_for_timeout(100)
        assert page.evaluate("document.body.scrollWidth<=innerWidth")
    browser.close()
    assert not errors, errors
    assert not requests, requests
    print("Offline browser integration passed, 0 external requests.")
