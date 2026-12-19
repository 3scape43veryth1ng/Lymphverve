"""Run from project root with Playwright + Chromium. Uses the standalone file offline."""

import csv
import gzip
import json
import shutil
import sys
import tempfile
import xml.etree.ElementTree as ET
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
    p = browser.new_page(viewport={"width": 1440, "height": 976}, accept_downloads=True)
    p.context.set_offline(True)
    errors = []
    p.on("pageerror", lambda e: errors.append(str(e) + " " + str(e.stack)))
    p.set_default_timeout(15000)
    p.set_content(Path("Lymphverve-Atlas.html").read_text(encoding="utf8"))

    def wait(s, t=15000):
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

    def read(sel):
        return p.locator(sel).inner_text()

    def val(sel):
        return p.locator(sel).input_value()

    def setnumber(sel, x):
        p.fill(sel, str(x))
        p.locator(sel).press("Tab")

    def upload(file):
        p.locator('[data-open="import"]:visible').first.click()
        p.set_input_files("#pick7", file)
        wait("!document.getElementById('confirm7').disabled")
        p.click("#confirm7")

    try:
        wait("document.getElementById('foot1').textContent.includes('369')")
        assert "2,108" in read("#foot0") and "276" in read("#foot0")
        assert "20 / 369" in read("#notice7")
        assert val("#data71") == "visium_pbs_0"
        p.mouse.move(10, 10)
        p.evaluate("document.fonts.ready")
        snap("example")
        p.click("#sNext")
        assert read("#sTime") == "10:10"
        p.click("#s3d")
        assert read("#clock") == "10:10"
        p.click("#prev")
        tab("slice")
        assert read("#sTime") == "10:00"
        p.click('[data-plane="xz"]')
        assert "Y 위치" in read("#sliceAxis") and "369" in read("#foot1")
        p.locator("#sDepth").evaluate(
            "(e)=>{e.value=31;e.dispatchEvent(new Event('input'))}"
        )
        assert "31" in read("#depthLabel")
        setnumber("#sPitch", 20)
        setnumber("#sThick", 15)
        assert "2,108" not in read("#foot0")
        p.click("#resetSlice")
        assert "2,108" in read("#foot0")
        p.select_option("#metric", "gene")
        p.select_option("#feature", "CD79A")
        assert "CP10K" in read("#foot0") and "Cd79a" in read("#foot1")
        snap("gene")
        p.select_option("#metric", "residual")
        assert "값 없음" in read("#inspect0") and "잔차" in read("#inspect1")
        p.select_option("#metric", "bt")
        p.click("#hexOut")

        def get(n, name):
            return download("#outOptions button >> nth=" + str(n), name)

        cells = list(csv.DictReader(get(1, "cell.csv").open(encoding="utf-8-sig")))
        assert len(cells) == 2108 and all(-12 <= float(r["normal"]) < 12 for r in cells)
        bins = list(csv.DictReader(get(3, "spots.csv").open(encoding="utf-8-sig")))
        assert len(bins) == 369 and sum(float(r["Unk"]) for r in bins) == 20
        assert ET.parse(get(5, "map.svg")).getroot().tag.endswith("svg")
        assert json.loads(get(6, "view.json").read_text())["time"] == 600
        p.click("#closeOut")
        p.select_option("#data71", "xenium_A_0")
        assert "88,480" in read("#foot1") and "42일" in read("#notice7")
        p.select_option("#metric", "native")
        p.select_option("#nativeLabel", "LEC")
        assert "LEC" in read("#foot1") and "값 없음" in read("#inspect0")
        snap("subtype")
        p.select_option("#metric", "type")
        p.set_viewport_size({"width": 390, "height": 844})
        assert p.evaluate("document.documentElement.scrollWidth<=390")
        snap("mobile")
        p.set_viewport_size({"width": 1440, "height": 976})
        tab("sources")
        assert p.locator("[data-enable=xenium_A_0]").is_disabled()
        snap("inputs")
        p.uncheck("#setBT")
        assert p.locator("#run7").is_disabled()
        p.check("#setBT")
        original = json.loads(download("#recipe7", "input.json").read_text())
        assert abs(original["parameters"]["bShare"] - 0.5236231772597825) < 1e-9
        print("Built-ins, maps, exports and 3D clock OK", flush=True)
        bad = f / "duplicated.csv"
        bad.write_text("id,cell_type,x,y\na,B,0,0\na,B,1,2\n")
        upload(bad)
        assert "중복 ID" in read("#reader7")
        p.click("#close7")
        user = f / "example.tsv.gz"
        text = "id\tsample\tcell_type\tx\ty\n" + "".join(
            f"{i}\t{s}\t{('NaiveB_special' if i < 30 else 'T cells')}\t{i * 2}\t{i % 4 * 4}\n"
            for s in ["rep1", "rep2"]
            for i in range(40)
        )
        with gzip.open(user, "wt") as fh:
            fh.write(text)
        upload(user)
        wait("document.getElementById('nData').textContent.includes('6 / 7')")
        assert val("[data-role7='0']") == "Other"
        p.select_option("[data-role7='0']", "B")
        p.uncheck("[data-enable=user1_1]")
        p.click("#use7")
        assert "40" in read("#foot1")
        p.select_option("#metric", "native")
        assert "NaiveB_special" in read("#foot1")
        p.click('[data-plane="yz"]')
        p.locator("#sDepth").evaluate(
            "(e)=>{e.value=31;e.dispatchEvent(new Event('input'))}"
        )
        setnumber("#targetPitch", 4)
        tab("sources")
        current = json.loads(download("#recipe7", "custom.json").read_text())
        assert len(current["btRefs"]) == 3 and current["btRefs"][-1]["share"] == 0.75
        assert current["parameters"]["bShare"] > original["parameters"]["bShare"]
        assert "inputs" not in current
        session = download("#save7", "s.json")
        assert json.loads(session.read_text())["inputs"][0][1]["text"] == text
        p.click("#dropSource")
        assert "4 / 6" in read("#nData")
        p.set_input_files("#projectFile", session)
        wait("document.getElementById('nData').textContent.includes('5 / 7')")
        tab("slice")
        assert (
            "40" in read("#foot1")
            and "NaiveB_special" in read("#foot1")
            and val("#targetPitch") == "4"
            and "31" in read("#depthLabel")
        )
        print(
            "Multi-section import, label mapping, exclusion and restore OK", flush=True
        )
        tab("sources")
        p.select_option("#runEnd", "60")
        p.click("#run7")
        wait(
            "document.getElementById('simMeta').textContent.includes('통합 비교 기록')",
            60000,
        )
        assert read("#sEnd") == "01:00", read("#sEnd")
        assert "기준" in read("#plotTitle0") and "통합" in read("#plotTitle1")
        p.click("#resetSlice")
        p.select_option("#metric", "bt")
        p.click("#hexOut")
        cfg = json.loads(get(6, "run.json").read_text())
        assert cfg["run"]["parameters"] == current["parameters"]
        p.click("#closeOut")
        tab("sources")
        p.uncheck("[data-enable=user1_0]")
        p.select_option("#runEnd", "600")
        p.click("#run7")
        wait(
            "document.getElementById('simMeta').textContent.includes('통합 비교 기록')",
            120000,
        )
        assert read("#sEnd") == "10:00"
        assert "2,108" in read("#foot0") and "2,089" in read("#foot1")
        p.mouse.move(10, 10)
        snap("paired")
        tab("lab")
        assert "95.1%" in read("#m1") and "35.1%" in read("#m0"), (
            read("#m0"),
            read("#m1"),
        )
        assert "76.9%" in read("#diag7") and "34.7%" in read("#diag7")
        snap("lab")
        print("Paired worker runs 60 and 600 min with live inputs OK", flush=True)
        tab("vis")
        tab("study")
        tab("slice")
        assert not errors, errors
    except Exception:
        print(
            "Console errors",
            errors,
            read("#toast7"),
            read("#simMeta"),
            read("#status"),
            flush=True,
        )
        snap("failed")
        raise
    finally:
        browser.close()
