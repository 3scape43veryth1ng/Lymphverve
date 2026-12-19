"""Run from project root with Playwright + Chromium. Uses the standalone file offline."""

import csv
import json
import shutil
import sys
import tempfile
from pathlib import Path

from playwright.sync_api import sync_playwright

with tempfile.TemporaryDirectory() as tmp, sync_playwright() as pw:
    f = Path(tmp)
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else f
    out.mkdir(parents=True, exist_ok=True)
    browser = pw.chromium.launch(
        executable_path=shutil.which("chromium"),
        args=["--no-sandbox", "--disable-dev-shm-usage"],
    )
    p = browser.new_page(viewport={"width": 1440, "height": 900}, accept_downloads=True)
    p.context.set_offline(True)
    errors = []
    p.on("pageerror", lambda e: errors.append(str(e) + " " + str(e.stack)))
    p.set_default_timeout(30000)
    p.set_content(Path("Lymphverve-Organ.html").read_text(encoding="utf8"))

    def wait(s, t=30000):
        p.wait_for_function(s, timeout=t)

    def snap(s):
        p.screenshot(path=out / (s + ".png"), full_page=True)

    def download(sel, n):
        with p.expect_download() as info:
            p.locator(sel).click()
        target = f / n
        info.value.save_as(target)
        return target

    def tab(name):
        p.click('[data-tab="' + name + '"]')

    wait("document.getElementById('live8').innerText.includes('실행')")
    wait("document.getElementById('clock8').innerText >= '00:00:12'")
    snap("home")
    p.click("#go8")
    wait("document.getElementById('live8').innerText.includes('정지')")
    prev = p.inner_text("#clock8")
    p.click("#step8")
    wait(f"document.getElementById('clock8').innerText != '{prev}'")
    p.click("[data-paint=anatomy]")
    snap("anatomy")
    p.click("#layer8frc")
    p.click("[data-paint=stress]")
    snap("frc")
    p.click("[data-paint=flow]")
    snap("flow")
    p.click("#defaults8")
    p.click("#next8")
    name = p.inner_text("#id8")
    p.click("#prev8")
    assert p.inner_text("#id8") != name
    p.click("#out8")
    cells = download("#exportOptions8 button:nth-child(1)", "cells.csv")
    assert len(list(csv.reader(cells.open(encoding="utf-8-sig")))) > 4600
    fields = download("#exportOptions8 button:nth-child(2)", "fields.csv")
    assert len(list(csv.reader(fields.open(encoding="utf-8-sig")))) > 1900
    run = json.loads(
        download("#exportOptions8 button:nth-child(5)", "run.json").read_text()
    )
    assert len(run["tubes"]) == 66 and run["initial"]["gates"] == 12
    assert (
        download("#exportOptions8 button:nth-child(6)", "view.png").stat().st_size
        > 100000
    )
    p.click("#close8")
    p.click("#slice8")
    wait("document.getElementById('data70').value==='organ'")
    assert not p.is_visible("#sTimeline")
    assert p.is_visible("#geometry8")
    p.check("#vessels8")
    p.check("#network8")
    snap("slice")
    p.click("#hexOut")
    svg = download("#outOptions button:nth-of-type(3)", "section.svg").read_text()
    assert "section-structures" in svg and '<use href="#h"' in svg
    p.click("#closeOut")
    p.uncheck("#vessels8")
    p.uncheck("#network8")
    p.click("[data-plane=yz]")
    p.select_option("#metric", "bt")
    p.click("#sliceBack8")
    p.click("#openMol8")
    print("Molecule", p.inner_text("#kInfo8"), flush=True)
    assert "136" in p.inner_text("#kInfo8")
    p.fill("#search8", "P63085")
    p.locator("#kinetable8 button").first.click()
    p.click("#simMol8")
    p.wait_for_timeout(600)
    p.click("#simMol8")
    print(p.inner_text("#molStat8"), flush=True)
    assert not p.inner_text("#molStat8").startswith("0단계")
    assert len(download("#saveMol8", "structure.csv").read_text().splitlines()) == 360
    diffusion = list(
        csv.DictReader(download("#transitOut8", "D.csv").open(encoding="utf-8-sig"))
    )
    assert len(diffusion) == 136
    assert all(
        0 <= float(x["probability"]) <= 1 and float(x["D_um2_s"]) > 0 for x in diffusion
    )
    p.select_option("#solvent8", "5")
    p.fill("#search8", "")
    snap("molecule")
    p.select_option("#afSelect8", "P31750")
    p.click("#mReset8")
    tab("sources")
    p.click("#apply8")
    wait("document.getElementById('mass8').innerText.includes('통합')")
    wait("document.getElementById('live8').innerText.includes('실행')")
    p.click("#go8")
    wait("document.getElementById('live8').innerText.includes('정지')")
    p.locator("#set8dp").evaluate(
        "el=>{el.value='0';el.dispatchEvent(new Event('change'))}"
    )
    wait("document.querySelector('#flows8 output').textContent==='0'")
    p.click("#zero8")
    wait("document.querySelector('#flows8 output').textContent!=='0'")
    p.select_option("#init8", "shuffle")
    p.select_option("#length8", "1000")
    p.click("#new8")
    wait("document.getElementById('mass8').innerText.includes('입자당')")
    tab("evidence8")
    snap("audit")
    p.click('[data-rec="0"]')
    wait("document.getElementById('live8').innerText.includes('기록')")
    assert p.inner_text("#clock8") == "00:00:00"
    assert not p.is_enabled("#go8")
    if "--partial" not in sys.argv:
        for k, h in [("1", "03"), ("2", "06")]:
            p.select_option("#archive8", k)
            wait(f"document.getElementById('clock8').innerText==='{h}:00:00'")
            snap("step" + h)
        p.click("#slice8")
        wait("document.getElementById('plotTitle0').innerText.includes('21600')")
        snap("h6slice")
        p.click("#sliceBack8")
    p.select_option("#archive8", "live")
    wait("document.getElementById('mass8').innerText.includes('입자당')")
    assert p.is_enabled("#go8")
    p.select_option("#init8", "access")
    p.select_option("#length8", "252")
    p.click("#new8")
    wait("document.getElementById('live8').innerText.includes('실행')")
    for w, h in [(1280, 800), (1024, 768), (760, 1000), (390, 844)]:
        p.set_viewport_size({"width": w, "height": h})
        p.wait_for_timeout(250)
        snap("w" + str(w))
        assert p.evaluate("document.body.scrollWidth<=window.innerWidth"), (
            w,
            p.evaluate("document.body.scrollWidth"),
        )
    assert not errors, errors
    browser.close()
    print(
        "Offline 3D, exports, controls, atlas, slice, molecular UI, records, resize OK"
    )
