from playwright.sync_api import sync_playwright
from pathlib import Path
import shutil, sys, csv

out = Path(sys.argv[1])
out.mkdir(exist_ok=True, parents=True)
with sync_playwright() as pw:
    b = pw.chromium.launch(
        executable_path=shutil.which("chromium"),
        args=["--no-sandbox", "--disable-dev-shm-usage"],
    )
    p = b.new_page(viewport={"width": 1440, "height": 970})
    p.context.set_offline(True)
    errors = []
    p.on("pageerror", lambda e: errors.append(str(e)))
    p.set_content(Path("Lymphverve-Boundaries.html").read_text())

    def shot(name):
        p.screenshot(path=out / (name + ".png"), full_page=True)

    def hit(sel):
        p.locator(sel).click()

    def txt(sel):
        return p.locator(sel).inner_text()

    def wait(js):
        p.wait_for_function(js, timeout=180000)

    wait('document.querySelector("#clock").innerText==="10:00"')
    print(txt("#stage"), errors, flush=True)
    shot("main")
    hit("#second")
    wait("document.querySelector('#clock').innerText==='20:00'")
    assert "830분" in txt("#m1")
    shot("example")
    hit("#first")
    wait("document.querySelector('#clock').innerText==='10:00'")
    assert "35.1%" in txt("#m1") and "100.0%" in txt("#m0")
    hit('[data-time="120"]')
    assert "170분" in txt("#m1")
    hit("#play")
    p.wait_for_timeout(400)
    hit("#play")
    hit('[data-time="60"]')
    p.select_option("#cut", "2")
    for mode in [1, 2, 3, 0]:
        hit('[data-mode="' + str(mode) + '"]')
        if mode == 1:
            shot("cells")
    hit("#net")
    hit("#labels")
    hit("#view")
    hit("[data-tab=vis]")
    shot("vis")
    assert "6.105" in txt("#gene")
    hit("[data-tab=study]")
    shot("study")
    assert "3/12" in txt("#studybody")
    hit("[data-tab=lab]")
    p.set_viewport_size({"width": 390, "height": 844})
    shot("mobile")
    print(
        "mobile width", p.evaluate("document.documentElement.scrollWidth"), flush=True
    )
    assert p.evaluate("document.documentElement.scrollWidth") <= 390
    p.set_viewport_size({"width": 1300, "height": 920})
    p.select_option("#cut", "1")
    p.select_option("#duration", "600")
    p.fill("#seed", "301")
    hit("#run")
    wait('document.querySelector("#run").innerText==="새로 계산"')
    print(txt("#status"), txt("#stage"), errors, flush=True)
    assert "35.1%" in txt("#m1")
    with p.expect_download() as dl:
        hit("#csv")
    dl.value.save_as(out / "replay.csv")
    rows = list(csv.DictReader((out / "replay.csv").open()))
    assert len(rows) == 366
    other = {
        (r["arm"], r["minute"], r["cut"]): r
        for r in csv.DictReader(
            open("boundary/results/series.csv", encoding="utf-8-sig")
        )
        if r["seed"] == "301"
    }
    for r in rows:
        o = other[r["arm"], r["minute"], r["threshold"]]
        for key in set(o) & set(r) - {"arm", "seed"}:
            assert abs(float(o[key]) - float(r[key])) < 1e-6, (key, o[key], r[key])
    assert not errors, errors
    print("verified", len(rows))
    b.close()
