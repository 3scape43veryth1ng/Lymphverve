"""Verify the offline study, trigger the 3D worker and export a matched run."""

from pathlib import Path
import sys, tempfile, csv, shutil, json
from playwright.sync_api import sync_playwright

with tempfile.TemporaryDirectory() as temp, sync_playwright() as pw:
    output = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(temp)
    output.mkdir(exist_ok=True, parents=True)
    fast = "--partial" in sys.argv
    b = pw.chromium.launch(
        executable_path=shutil.which("chromium"),
        args=["--no-sandbox", "--disable-dev-shm-usage"],
    )
    p = b.new_page(viewport={"width": 1440, "height": 960}, accept_downloads=True)
    p.context.set_offline(True)
    errors = []
    p.on("pageerror", lambda e: errors.append(str(e) + str(e.stack)))
    p.set_default_timeout(45000)

    def snap(v):
        p.screenshot(path=output / (v + ".png"), full_page=True)

    def get(k):
        return p.inner_text("#" + k)

    def pick(k, v):
        p.select_option("#" + k, str(v))

    def wait(expr):
        try:
            p.wait_for_function(expr)
        except Exception:
            print(errors, flush=True)
            raise

    def click(k):
        p.click("#" + k)

    def save(sel, f):
        with p.expect_download() as d:
            p.locator(sel).click()
        loc = Path(temp) / f
        d.value.save_as(loc)
        return loc

    p.set_content(Path("Lymphverve-Seeds.html").read_text(encoding="utf-8"))
    wait(
        "document.getElementById('time9').innerText || document.getElementById('wait9').innerText.includes('실패')"
    )
    snap("study")
    print(get("wait9") if p.is_visible("#wait9") else get("read9"), errors, flush=True)
    assert "74.0%" in get("read9")
    assert "1곳" in get("stats90") and "2곳" in get("stats91")
    assert "FDC 유사 1개" in get("local9") and "섬유 1개" in get("local9")
    assert not p.is_visible("#parm9")
    click("vol9")
    snap("volume")
    p.uncheck("#frc9")
    click("reset9")
    p.check("#frc9")
    click("plane9")
    click("forward9")
    assert get("time9") == "341분" and "보조 관측" in get("stats90")
    click("end9")
    assert "10분" in get("stats90") and "180분" in get("stats91")
    pick("cut9", "75%")
    assert "120분" in get("stats90")
    click("example9")
    for w, h in [(1140, 800), (1024, 768), (780, 1020), (390, 844)]:
        p.set_viewport_size({"width": w, "height": h})
        p.wait_for_timeout(200)
        snap("study" + str(w))
        assert p.evaluate("document.body.scrollWidth<=window.innerWidth"), (
            w,
            p.evaluate("document.body.scrollWidth"),
        )
    p.set_viewport_size({"width": 1440, "height": 960})
    pick("cohort9", "fixed")
    pick("P9", "301")
    pick("M9", "301")
    wait(
        "document.querySelector('#matrix9 .chosen9')?.dataset.key==='fixed-302-301-301-base'"
    )
    click("end9")
    assert "150분" in get("stats91")
    snap("fixed")
    p.click("#paired9 summary")
    wait("document.querySelector('#abdiff9').innerText.includes('-40분')")
    assert "190분" in get("abstat90") and "150분" in get("abstat91")
    snap("paired")
    pick("pairFactor9", "P")
    wait("document.querySelector('#abtitle90').innerText.includes('세포 배치')")
    assert "110분" in get("abstat91")
    pick("pairFactor9", "M")
    wait("document.querySelector('#abtitle90').innerText.includes('운동')")
    assert "140분" in get("abstat91")
    pick("pairView9", "original")
    wait("document.querySelector('#abdiff9').innerText.includes('　0분')")
    p.click("#paired9 summary")
    pick("P9", "302")
    wait(
        "document.querySelector('#matrix9 .chosen9')?.dataset.key==='fixed-302-302-301-base'"
    )
    assert "110분" in get("stats91")
    click("reason9")
    p.locator('#audit9 article:last-child button[data-minute="240"]').click()
    assert get("time9") == "240분" and "68.8%" in get("audit9")
    assert "실질 후보 기준 미달" in get("reason9")
    snap("audit")
    click("reason9")
    pick("P9", "301")
    wait(
        "document.querySelector('#matrix9 .chosen9')?.dataset.key==='fixed-302-301-301-base'"
    )
    click("end9")
    if not fast:
        pick("M9", "303")
        wait(
            "document.querySelector('#matrix9 .chosen9')?.dataset.key==='fixed-302-301-303-base'"
        )
        pick("cohort9", "test")
        pick("condition9", "noTaxis")
        wait(
            "document.querySelector('#matrix9 .chosen9')?.dataset.key==='fixed-302-301-301-noTaxis'"
        )
        assert "0쌍" in get("stats91")
        snap("checks")
        pick("condition9", "base")
        wait(
            "document.querySelector('#matrix9 .chosen9')?.dataset.key==='fixed-302-301-301-base'"
        )
    fn = save("#results9", "data.csv")
    with fn.open(encoding="utf-8-sig") as f:
        summaries = list(csv.DictReader(f))
        print(len(summaries), "timepoints × thresholds × masks", flush=True)
        if not fast:
            assert len(summaries) == (28 * 37 + 84) * 6
    click("launch9")
    wait(
        "document.getElementById('size8').innerText.includes('F 302') && document.getElementById('clock8').innerText>='00:00:06'"
    )
    click("go8")
    wait("document.getElementById('live8').innerText.includes('정지')")
    click("layer8frc")
    snap("restart")
    assert "P 301" in get("size8") and "M 301" in get("size8")
    click("out8")
    cfg = json.loads(
        save("#exportOptions8 button:nth-child(5)", "run.json").read_text()
    )
    assert cfg["config"]["bankF"] == 302 and cfg["initial"]["relocated"] == 95
    click("close8")
    click("slice8")
    wait("document.getElementById('data70').value==='organ'")
    assert p.is_visible("#geometry8")
    p.click("button[data-tab=factors]")
    assert p.is_visible("#suite9")
    assert not errors, errors
    print(
        "Offline map, timeline, matched simulation, data export and linked section passed"
    )
    b.close()
