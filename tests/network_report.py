"""Check the interactive research report offline and print its primary view."""

import csv
import shutil
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright

folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("v10/results")
with (folder / "endpoints.csv").open(encoding="utf8") as handle:
    rows = list(csv.DictReader(handle))
assert len(rows) == 12
with sync_playwright() as pw:
    browser = pw.chromium.launch(executable_path=shutil.which("chromium"))
    p = browser.new_page(viewport={"width": 1240, "height": 960})
    p.context.set_offline(True)
    errors = []
    p.on("pageerror", lambda err: errors.append(str(err)))
    p.set_content((folder / "report.html").read_text(encoding="utf8"))
    assert p.locator("#detail tr").count() == 12
    for support in ("all", "tissue"):
        p.select_option("#area", support)
        for level in ("65", "75", "70"):
            p.select_option("#cut", level)
            count = sum(float(r[support + level + "_minutes"]) >= 120 for r in rows)
            assert p.inner_text("#status").startswith(str(count) + " of 12 ")
            print(support, level, count)
    assert not errors, errors
    p.pdf(
        path=folder / "report.pdf",
        format="A4",
        print_background=True,
        display_header_footer=True,
        header_template="<div></div>",
        footer_template="""<div style="padding:0 14mm;width:100%;box-sizing:border-box;display:flex;justify-content:space-between;font:10px Arial;color:#3b596c"><span>Lymphverve was created by Hyeonjun Jeon (KAIST).</span><span>MODEL STUDY　/　<span class="pageNumber"></span>　·　<span class="totalPages"></span></span></div>""",
        margin={"top": "13mm", "bottom": "18mm", "left": "14mm", "right": "14mm"},
    )
    browser.close()
