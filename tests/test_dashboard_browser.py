"""The controls of the dashboard, in a real browser. Skipped without R, playwright or a browser."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import pytest

from pypsass.analysis import run_analysis
from pypsass.figures import IgvInfo, render_dashboard
from pypsass.view import write_dashboard_files

from .conftest import make_bam
from .test_figures import SMALL, needs_r, snp_tables, window_table
from .test_view import start_server

sync_api = pytest.importorskip("playwright.sync_api")

pytestmark = needs_r

WEBGL = [
    "--use-gl=angle",
    "--use-angle=swiftshader",
    "--enable-webgl",
    "--ignore-gpu-blocklist",
    "--enable-unsafe-swiftshader",
]
LENGTHS = {"Chr1": 50_000, "Chr2": 30_000, "NA": 20_000, "scaffold_1": 8_000, "scaffold_2": 8_000}
PANELS = "Object.keys(g.layout).filter(k => k.startsWith('yaxis')).map(k => g.layout[k].title.text)"


@pytest.fixture(scope="module")
def browser():
    with sync_api.sync_playwright() as playwright:
        try:
            # display variables of some dev containers (Wayland) break software WebGL: plots would
            # then be replaced by a "no WebGL" message that swallows the mouse
            display = {"WAYLAND_DISPLAY", "DISPLAY", "XDG_SESSION_TYPE"}
            env = {k: v for k, v in os.environ.items() if k not in display}
            instance = playwright.chromium.launch(args=WEBGL, env=env)
        except sync_api.Error as exc:
            pytest.skip(f"no browser: {exc.message.splitlines()[0]}")
        yield instance
        instance.close()


@pytest.fixture(scope="module")
def dashboard(tmp_path_factory) -> Path:
    tmp = tmp_path_factory.mktemp("dashboard")
    windows = window_table(tmp / "windows.tsv", LENGTHS)
    table = pd.read_csv(windows, sep="\t", keep_default_na=False, dtype={"contig": str})
    table["fst"] = table["fst"].astype(object)
    table.loc[(table["contig"] == "Chr2") & (table["pos"] < 10_000), "fst"] = "NA"
    table.to_csv(windows, sep="\t", index=False)
    snps, indels, fst = snp_tables(tmp, "Chr1")
    snp_rows = pd.read_csv(snps, sep="\t", keep_default_na=False)
    snp_rows.loc[snp_rows["pos"] > 5, "pool"] = "male"
    snp_rows.to_csv(snps, sep="\t", index=False)
    output = tmp / "dashboard.html"
    bounds = {name: (0, length) for name, length in LENGTHS.items()}
    render_dashboard(windows, snps, indels, fst, bounds, output)
    return output


class Page:
    """An opened dashboard, recording its errors and any network request."""

    def __init__(self, browser, path: Path | str):
        self.page = browser.new_page(viewport={"width": 1200, "height": 900})
        self.errors: list[str] = []
        self.requests: list[str] = []
        self.page.on("pageerror", lambda e: self.errors.append(str(e)))
        self.page.on("console", lambda m: self.errors.append(m.text) if m.type == "error" else None)
        self.page.on(
            "request",
            # file:, and blob: URLs made by the page itself, are local
            lambda r: (
                self.requests.append(r.url) if not r.url.startswith(("file:", "blob:")) else None
            ),
        )
        self.page.goto(path if isinstance(path, str) else f"file://{path}")

    def ready(self) -> "Page":
        self.page.wait_for_selector("#plot .main-svg")
        self.settle()
        return self

    def settle(self) -> None:
        self.page.wait_for_timeout(300)

    def plot(self, expression: str):
        return self.page.evaluate(
            f"(() => {{ const g = document.getElementById('plot'); return {expression}; }})()"
        )

    def contig(self, name: str):
        return self.page.locator("#contig-list .row").filter(
            has=self.page.get_by_text(name, exact=True)
        )

    def only(self, name: str) -> None:
        self.contig(name).locator(".only").click()
        self.settle()

    def metric(self, group: str, name: str):
        rows = self.page.locator(f"#metric-list [data-table='{group}'] .row")
        return rows.filter(has=self.page.get_by_text(name, exact=True)).first.locator("input")

    def drag(self, start: float, end: float) -> None:
        box = self.page.locator("#plot .nsewdrag").first.bounding_box()
        y = box["y"] + box["height"] / 2
        self.page.mouse.move(box["x"] + box["width"] * start, y)
        self.page.mouse.down()
        self.page.mouse.move(box["x"] + box["width"] * end, y, steps=6)
        self.page.mouse.up()
        self.settle()

    def double_click(self) -> None:
        box = self.page.locator("#plot .nsewdrag").first.bounding_box()
        self.page.mouse.dblclick(box["x"] + box["width"] / 2, box["y"] + box["height"] / 2)
        self.settle()

    def x_range(self) -> list[float]:
        return self.plot("g.layout.xaxis.range")

    def visible_contigs(self) -> int:
        return self.page.evaluate(
            "[...document.querySelectorAll('#contig-list .row')]"
            ".filter(r => r.offsetParent !== null).length"
        )

    def count(self) -> int:
        return int(self.page.inner_text("#contig-count").split()[0])


@pytest.fixture
def page(browser, dashboard):
    opened = Page(browser, dashboard).ready()
    yield opened
    assert opened.errors == []
    assert opened.requests == []
    opened.page.close()


def test_segregation_charts(browser, bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    opened = Page(browser, out.dashboard).ready()
    opened.page.click("#tab-summary")
    opened.settle()
    for chart in ("segregation-freq-plot", "segregation-depth-plot"):
        opened.page.wait_for_selector(f"#{chart} .heatmaplayer")
        assert opened.page.locator(f"#{chart}").bounding_box()["height"] > 500
    assert opened.errors == []
    opened.page.close()


def test_sex_system_table(browser, bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    expected = json.loads(out.summary.read_text())["sex_system"]
    opened = Page(browser, out.dashboard).ready()
    opened.page.click("#tab-summary")
    opened.settle()
    verdict = opened.page.inner_text("#sex-system-table")
    assert expected["system"] in verdict
    assert expected["genome_sex"] in verdict
    assert "Sex-limited depth" in opened.page.inner_text("#sex-evidence-table")
    assert opened.errors == []
    opened.page.close()


def test_defaults(page):
    # the window table of the tests has no sex_linkage_score and no posterior
    assert page.plot(PANELS) == ["fst", "diff_female_male_snps", "depth_ratio"]
    assert page.count() == len(LENGTHS)
    assert page.plot("g.layout.xaxis.anchor") == "y3"  # the axis is under the last panel
    # alternate contigs use a lighter shade
    assert panel_colours(page, 0) == {"#222222", "#9A9A9A"}
    # every window of the test table has more male SNPs; both pools have the same depth
    assert {"#0072B2", "#7CC4EE"} <= panel_colours(page, 1)
    assert panel_colours(page, 2) == {"#222222", "#9A9A9A"}
    page.metric("windows", "female_snps").check()
    page.settle()
    assert panel_colours(page, 1) == {"#D55E00", "#F2A65E"}
    # one colour per trace: a colour per point is slow to draw
    assert page.plot("g.data.every(d => typeof d.marker.color === 'string')")


def panel_colours(page, n: int) -> set[str]:
    axis = "y" if n == 0 else f"y{n + 1}"
    return set(page.plot(f"g.data.filter(d => d.yaxis === '{axis}').map(d => d.marker.color)"))


def test_wheel_over_the_plots_scrolls_the_page(page):
    for metric in ("female_snps", "male_snps", "depth_female", "depth_male"):
        page.metric("windows", metric).check()
    page.settle()
    box = page.page.locator("#plot").bounding_box()
    before = page.plot("g.layout.yaxis.range && g.layout.yaxis.range.slice()")
    page.page.mouse.move(box["x"] + box["width"] / 2, box["y"] + 150)
    page.page.mouse.wheel(0, 300)
    page.settle()
    assert page.page.evaluate("document.querySelector('main').scrollTop") > 0
    assert page.plot("g.layout.yaxis.range && g.layout.yaxis.range.slice()") == before


def test_search_hides_the_other_contigs(page):
    page.page.fill("#contig-search", "scaffold")
    assert page.visible_contigs() == 2
    page.page.click("#contigs-none")
    page.settle()
    assert page.count() == len(LENGTHS) - 2  # only those shown
    page.page.fill("#contig-search", "")
    assert page.visible_contigs() == len(LENGTHS)
    page.page.fill("#contig-search", "scaffold")
    page.page.click("#contigs-all")
    page.settle()
    assert page.count() == len(LENGTHS)


def test_contig_named_na_is_usable(page):
    page.only("NA")
    assert page.count() == 1
    assert page.plot("g.layout.xaxis.title.text").startswith("NA ")
    assert page.x_range() == [0, LENGTHS["NA"]]
    # hovering a point names the contig and the position
    point = page.plot(
        "(() => { const f = g._fullLayout, b = g.getBoundingClientRect();"
        " return {x: b.left + f.xaxis._offset + f.xaxis.l2p(g.data[0].x[10]),"
        " y: b.top + f.yaxis._offset + f.yaxis.l2p(g.data[0].y[10])}; })()"
    )
    page.page.mouse.move(point["x"], point["y"])
    page.settle()
    assert "NA:10,500" in page.page.text_content("#plot .hoverlayer")


def test_several_contigs(page):
    page.page.click("#contigs-none")
    page.settle()
    assert page.page.inner_text("#message") == "Select at least one contig."
    for name in ("Chr1", "NA"):
        page.contig(name).locator("input").check()
    page.settle()
    assert not page.page.is_visible("#message")
    assert page.plot("g.layout.xaxis.ticktext") == ["Chr1", "NA"]
    assert page.x_range() == [0, LENGTHS["Chr1"] + LENGTHS["NA"]]


def test_region_boxes(page):
    assert page.page.is_disabled("#region-start")
    page.only("Chr1")
    assert page.page.input_value("#region-start") == "1"
    assert page.page.input_value("#region-end") == "50000"
    page.page.fill("#region-start", "10001")
    page.page.fill("#region-end", "20000")
    page.page.click("#region-apply")
    page.settle()
    assert page.x_range() == [10_000.5, 20_000.5]
    page.page.fill("#region-start", "30000")
    page.page.click("#region-apply")
    assert "error" in page.page.get_attribute("#region-note", "class")
    assert page.x_range() == [10_000.5, 20_000.5]
    page.page.click("#region-reset")
    page.settle()
    assert page.x_range() == [0, 50_000]


def test_region_is_exactly_the_positions_asked(page):
    page.only("Chr1")
    page.page.fill("#region-start", "1000")
    page.page.fill("#region-end", "1000")  # one base is a valid region
    page.page.click("#region-apply")
    page.settle()
    low, high = page.x_range()
    assert low < 1000 < high
    assert page.page.input_value("#region-start") == "1000"
    assert page.page.input_value("#region-end") == "1000"
    page.page.fill("#region-end", "2000")
    page.page.click("#region-apply")
    page.settle()
    low, high = page.x_range()
    assert 999 < low <= 1000 and 2000 <= high < 2001  # no neighbouring position is drawn
    assert page.page.input_value("#region-start") == "1000"
    assert page.page.input_value("#region-end") == "2000"


def test_snapshots_are_listed_restored_and_exported_as_bed(page, tmp_path):
    assert not page.page.is_disabled("#snap-add")  # several contigs: one segment each
    assert page.page.is_disabled("#snap-export")
    page.only("Chr1")
    page.page.click("#snap-add")  # the whole contig
    page.page.fill("#region-start", "100")
    page.page.fill("#region-end", "200")
    page.page.click("#region-apply")
    page.settle()
    page.page.click("#snap-add")
    page.page.click("#snap-add")  # a duplicate
    labels = page.page.locator("#snap-list .snap-go").all_inner_texts()
    assert labels == [f"Chr1:1-{LENGTHS['Chr1']}", "Chr1:100-200"]

    with page.page.expect_download() as download:
        page.page.click("#snap-export")
    path = tmp_path / "out.bed"
    download.value.save_as(path)
    assert download.value.suggested_filename == "pypsass_intervals.bed"
    assert path.read_text().splitlines() == [
        f"Chr1\t0\t{LENGTHS['Chr1']}\tChr1:1-{LENGTHS['Chr1']}",
        "Chr1\t99\t200\tChr1:100-200",
    ]

    page.only("NA")  # another view, then back to a saved interval
    page.page.locator("#snap-list .snap-go").nth(1).click()
    page.settle()
    assert page.x_range() == [99.5, 200.5]
    assert page.count() == 1
    page.page.locator("#snap-list .snap-del").first.click()
    assert page.page.locator("#snap-list .snap-go").count() == 1
    page.page.click("#snap-clear")
    assert page.page.is_disabled("#snap-export")


def test_snapshots_survive_a_reload(page):
    page.only("Chr1")
    page.page.click("#snap-add")
    page.page.fill("#region-start", "100")
    page.page.fill("#region-end", "200")
    page.page.click("#region-apply")
    page.settle()
    page.page.click("#snap-add")
    labels = page.page.locator("#snap-list .snap-go").all_inner_texts()
    assert len(labels) == 2
    page.page.reload()
    page.ready()
    assert page.page.locator("#snap-list .snap-go").all_inner_texts() == labels
    page.page.locator("#snap-list .snap-del").first.click()
    page.page.reload()
    page.ready()
    assert page.page.locator("#snap-list .snap-go").all_inner_texts() == labels[1:]
    page.page.click("#snap-clear")
    page.page.reload()
    page.ready()
    assert page.page.locator("#snap-list .snap-go").count() == 0


def test_bed_import_adds_intervals(page, tmp_path):
    page.only("Chr1")
    page.page.click("#snap-add")
    first = page.page.locator("#snap-list .snap-go").all_inner_texts()
    bed = tmp_path / "in.bed"
    bed.write_text("Chr1\t0\t10\nChr1\t100\t200\nnot_a_contig\t0\t5\n")
    page.page.set_input_files("#snap-file", str(bed))
    page.page.wait_for_function("document.querySelectorAll('#snap-list .snap-go').length >= 3")
    labels = page.page.locator("#snap-list .snap-go").all_inner_texts()
    assert labels[0] == first[0] and "Chr1:1-10" in labels and "Chr1:101-200" in labels
    assert "not in this run" in page.page.inner_text("#snap-note")
    page.page.set_input_files("#snap-file", str(bed))  # duplicates are not added twice
    page.page.wait_for_function("document.querySelector('#snap-note').textContent.includes('Imported 0')")
    assert page.page.locator("#snap-list .snap-go").count() == len(labels)


def test_snapshot_of_several_contigs_is_cut_by_contig(page, tmp_path):
    page.page.click("#snap-add")  # all the contigs, in full
    page.page.evaluate(
        "Plotly.relayout(document.getElementById('plot'), {'xaxis.range': [40000, 60000]})"
    )
    page.settle()
    page.page.click("#snap-add")  # the end of Chr1 and the start of Chr2
    labels = page.page.locator("#snap-list .snap-go").all_inner_texts()
    assert labels == [
        "Chr1:1-50000 … scaffold_2:1-8000 (5 contigs)",
        "Chr1:40000-50000 … Chr2:1-10000 (2 contigs)",
    ]
    with page.page.expect_download() as download:
        page.page.click("#snap-export")
    path = tmp_path / "out.bed"
    download.value.save_as(path)
    lines = [line.split("\t")[:3] for line in path.read_text().splitlines()]
    assert lines[-2:] == [["Chr1", "39999", "50000"], ["Chr2", "0", "10000"]]
    assert len(lines) == 7

    page.only("NA")
    page.page.locator("#snap-list .snap-go").nth(1).click()
    page.settle()
    assert page.count() == 2
    assert page.x_range()[1] == 60000.5


def test_panning_off_the_contig_leaves_consistent_boxes(page):
    page.only("Chr1")
    page.page.evaluate(
        "Plotly.relayout('plot', {'xaxis.range[0]': 60000, 'xaxis.range[1]': 70000})"
    )
    page.settle()
    assert page.page.input_value("#region-start") == ""
    assert page.page.input_value("#region-end") == ""


def test_drag_and_double_click_zoom(page):
    page.only("Chr1")
    page.drag(0.2, 0.4)
    low, high = page.x_range()
    assert low == pytest.approx(10_000, abs=2_000)
    assert high == pytest.approx(20_000, abs=2_000)
    assert abs(int(page.page.input_value("#region-start")) - low) < 2
    page.metric("windows", "avg_het_male").check()
    page.settle()
    assert page.x_range() == [low, high]  # a new metric keeps the zoom
    page.double_click()
    assert page.x_range() == [0, 50_000]  # the contig, not the range first drawn


def test_zoom_still_works_after_selecting_nothing(page):
    page.page.click("#contigs-none")
    page.settle()
    page.page.click("#contigs-all")
    page.settle()
    total = sum(LENGTHS.values())
    page.drag(0.2, 0.4)
    assert page.x_range()[1] == pytest.approx(0.4 * total, abs=0.03 * total)
    page.metric("windows", "avg_het_male").check()
    page.settle()
    assert page.x_range()[1] == pytest.approx(0.4 * total, abs=0.03 * total)
    page.double_click()
    assert page.x_range() == [0, total]


def test_metric_groups(page):
    groups = page.page.locator("#metric-list h3").all_inner_texts()
    # the window table of the tests has no sex-linkage model: two of the four window groups
    assert groups == [
        "Core signals", "Data",
        "pool_specific_snps.tsv", "pool_specific_indels.tsv", "fst_sites.tsv",
    ]  # fmt: skip
    before = page.plot("g.data.length")
    page.metric("pool_specific_snps", "mapq_female").check()
    page.settle()
    assert page.plot("g.data.length") == before + 4  # two pools, two tones of contigs
    assert page.plot("g.data.filter(d => d.showlegend).map(d => d.name)") == [
        "Female-specific",
        "Male-specific",
    ]
    page.metric("pool_specific_snps", "mapq_male").check()
    page.settle()
    assert page.plot("g.data.filter(d => d.showlegend).length") == 2
    page.metric("fst_sites", "fst").check()
    page.settle()
    assert "site fst" in page.plot(PANELS)
    page.metric("fst_sites", "fst").uncheck()
    page.settle()
    assert "site fst" not in page.plot(PANELS)


def test_window_metrics_by_approach(browser, tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"Chr1": 20_000})
    table = pd.read_csv(windows, sep="\t")
    for model in ("freq", "depth", "joint"):
        table[f"post_{model}_xy"] = 0.9
        table[f"post_{model}_zw"] = 0.05
    for column in ("n_sites_model", "d_x", "pc1_var", "a_new_column", "male_indels"):
        table[column] = 1.0
    table.to_csv(windows, sep="\t", index=False)
    snps, indels, fst = snp_tables(tmp_path, "Chr1")
    render_dashboard(
        windows, snps, indels, fst, {"Chr1": (0, 20_000)}, tmp_path / "d.html", summary=None
    )
    opened = Page(browser, tmp_path / "d.html").ready()
    groups = opened.page.evaluate(
        "Object.fromEntries([...document.querySelectorAll('#metric-list [data-table=windows]')]"
        ".map(d => [d.querySelector('h3').textContent,"
        " [...d.querySelectorAll('.row label')].map(l => l.textContent)]))"
    )
    assert list(groups) == ["Core signals", "Model decision", "Data", "Model details"]
    assert {"fst", "male_indels", "diff_female_male_indels", "depth_ratio"} <= set(groups["Core signals"])
    assert groups["Model decision"] == [
        "posterior_frequency", "posterior_depth", "posterior_integrated"
    ]  # fmt: skip
    assert groups["Data"][0] == "pc1_var" and groups["Data"][-1] == "a_new_column"
    assert groups["Model details"] == ["n_sites_model", "d_x"]
    # no column is listed twice or left out
    listed = [metric for metrics in groups.values() for metric in metrics]
    assert len(listed) == len(set(listed))
    expected = {c for c in table.columns if c not in ("contig", "start", "end", "pos")}
    expected = {c for c in expected if not c.startswith("post_")}
    assert set(listed) == expected | set(groups["Model decision"])
    # the panels follow the list, whatever the order of ticking
    opened.metric("windows", "d_x").check()
    opened.metric("windows", "male_indels").check()
    opened.settle()
    panels = opened.plot(PANELS)
    assert panels == [metric for metric in listed if metric in panels]
    # every group starts open and can be folded, which keeps its metrics ticked
    assert opened.page.evaluate("[...document.querySelectorAll('#metric-list details')]"
                                ".every(d => d.open)")  # fmt: skip
    opened.page.click("#metric-list summary:has-text('Model details')")
    assert not opened.metric("windows", "d_x").is_visible()
    assert opened.plot(PANELS) == panels
    assert opened.errors == []
    opened.page.close()


def test_missing_values_are_gaps(page):
    page.only("Chr2")
    values = page.plot("Array.from(g.data[0].y)")
    assert np.isnan(values[:9]).all()  # NaN is not drawn
    assert 0 not in values
    assert np.isclose(values[20], 0.1)


def test_no_metric(page):
    page.page.evaluate(
        "document.querySelectorAll('#metric-list input:checked').forEach(c => c.click())"
    )
    page.settle()
    assert page.page.inner_text("#message") == "Select at least one metric."


def test_unusual_contig_name(browser, tmp_path):
    name = 'a</script><b>"x"&T'
    windows = window_table(tmp_path / "windows.tsv", {name: 5000, "c": 5000})
    snps, indels, fst = snp_tables(tmp_path, name)
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, indels, fst, {name: (0, 5000), "c": (0, 5000)}, output)
    opened = Page(browser, output).ready()
    assert opened.errors == []
    labels = opened.page.locator("#contig-list label span").all_inner_texts()
    assert labels == [name, "c"]  # as text, not as HTML
    assert opened.page.locator("#contig-list b").count() == 0
    opened.page.close()


def test_rows_left_out_are_stated(browser, tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"c": 9000})
    snps, indels, fst = snp_tables(tmp_path)
    output = tmp_path / "d.html"
    bounds = {"c": (0, 9000)}
    render_dashboard(windows, snps, indels, fst, bounds, output, max_rows=3, max_windows=4)
    opened = Page(browser, output).ready()
    notices = opened.page.locator("#notices p").all_inner_texts()
    assert len(notices) == 4
    assert notices[0].startswith("windows.tsv: showing 4 of 9 rows")
    assert notices[2].startswith("pool_specific_indels.tsv: showing 3 of 10 rows (evenly spaced")
    assert notices[3].startswith("fst_sites.tsv: showing 3 of 10 rows (the highest Fst)")
    opened.page.close()


def test_page_that_cannot_load_says_so(browser, dashboard, tmp_path):
    html = dashboard.read_text(encoding="utf-8")
    start = html.index('id="data">') + len('id="data">')
    broken = tmp_path / "broken.html"
    broken.write_text(html[:start] + "{" + html[html.index("</script>", start) :], encoding="utf-8")
    opened = Page(browser, broken)
    opened.page.wait_for_selector("#message:not([hidden])")
    assert opened.page.inner_text("#message").startswith("The dashboard could not load")
    opened.page.close()


def test_contig_bands_are_limited(browser, tmp_path):
    lengths = {f"s{i}": 2000 for i in range(401)}
    windows = window_table(tmp_path / "windows.tsv", lengths)
    snps, indels, fst = snp_tables(tmp_path, "s0")
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, indels, fst, {n: (0, ln) for n, ln in lengths.items()}, output)
    opened = Page(browser, output).ready()
    assert opened.plot("g.layout.shapes.length") == 0  # too many contigs to shade
    opened.page.click("#contigs-none")
    opened.page.fill("#contig-search", "s1")
    opened.page.click("#contigs-all")
    opened.settle()
    assert opened.count() == 111
    assert opened.plot("g.layout.shapes.length") == 55  # shaded again with fewer contigs
    assert opened.errors == []
    opened.page.close()


# --- IGV panel ---

IGV_LENGTHS = {"chr1": 50, "chr2": 30, "big": 200_000}
IGV_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=50>
##contig=<ID=chr2,length=30>
##contig=<ID=big,length=200000>
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM
chr1\t10\t.\tA\tG\t.\t.\t.\tAD\t2,2\t4,0
"""


@pytest.fixture(scope="module")
def igv_run(tmp_path_factory) -> dict[str, Path]:
    """A dashboard with an IGV panel, and the BAM and VCF files to open in it.

    Female reads carry G at chr1:10, a VCF SNP (REF A), and one read has C at chr1:20, which is
    not in the VCF. Male reads are all A.
    """
    tmp = tmp_path_factory.mktemp("igv")
    a30 = "A" * 30
    alt = "A" * 9 + "G" + "A" * 20
    error = "A" * 19 + "C" + "A" * 10
    female = make_bam(
        tmp / "female.bam",
        [("chr1", 0, alt, 60), ("chr1", 0, alt, 60), ("chr1", 0, a30, 60), ("chr1", 0, error, 60)],
    )
    male = make_bam(tmp / "male.bam", [("chr1", 0, a30, 60) for _ in range(4)])
    vcf = tmp / "pools.vcf"
    vcf.write_text(IGV_VCF)
    vcf_gz = Path(pysam.tabix_index(str(vcf), preset="vcf", force=True, csi=True))
    windows = window_table(tmp / "windows.tsv", IGV_LENGTHS, step=10_000)
    snps, indels, fst = snp_tables(tmp, "chr1")
    output = tmp / "dashboard.html"
    bounds = {name: (0, length) for name, length in IGV_LENGTHS.items()}
    igv = IgvInfo(IGV_LENGTHS, female.name, male.name, vcf_gz.name, 0)
    render_dashboard(windows, snps, indels, fst, bounds, output, igv=igv)
    write_dashboard_files(tmp / "dashboard_files.json", female, male, vcf_gz)
    return {
        "dashboard": output,
        "female": female,
        "female_index": Path(str(female) + ".bai"),
        "male": male,
        "male_index": Path(str(male) + ".bai"),
        "vcf": vcf_gz,
        "vcf_index": Path(str(vcf_gz) + ".csi"),
    }


@pytest.fixture
def igv_page(browser, igv_run):
    opened = Page(browser, igv_run["dashboard"]).ready()
    yield opened
    assert opened.errors == []
    assert opened.requests == []  # the files are read locally: no network request
    opened.page.close()


def open_files(page: Page, files: list[Path], status: str) -> str:
    vcfs = [str(f) for f in files if ".vcf" in f.name]
    bams = [str(f) for f in files if ".vcf" not in f.name]
    if bams:
        page.page.set_input_files("#igv-bam-files", bams)
    if vcfs:
        page.page.set_input_files("#igv-vcf-files", vcfs)
    page.page.wait_for_function(
        f"document.getElementById('igv-status').textContent.includes({status!r})"
    )
    page.settle()
    return page.page.inner_text("#igv-status")


def igv_locus(page: Page) -> list:
    return page.page.evaluate(
        "(() => { const f = window.pypsassIgv().referenceFrameList[0];"
        " return [f.chr, Math.round(f.start), Math.round(f.end)]; })()"
    )


# Positions (0-based) where a read base differs from the sequence IGV compares it to, and where
# the coverage is coloured, for the reads of one pool over chr1.
MISMATCHES = """async (pool) => {
  const browser = window.pypsassIgv();
  const track = browser.trackViews.map((v) => v.track).find((t) => t.name === pool);
  const c = await track.featureSource.getAlignments("chr1", 0, 50);
  const reads = c.alignments.flatMap((a) => a.paired ? [a.firstAlignment, a.secondAlignment] : [a]);
  const bases = new Set();
  for (const read of reads) {
    for (const block of read.blocks) {
      for (let j = 0; j < block.len; j++) {
        const bp = block.start + j;
        if (read.seq[block.seqOffset + j] !== c.sequence[bp - c.start]) bases.add(bp);
      }
    }
  }
  const coverage = [];
  for (let bp = c.start; bp < c.end; bp++) {
    const item = c.coverageMap.coverage[bp - c.coverageMap.bpStart];
    if (item && item.isMismatch(c.sequence[bp - c.start])) coverage.push(bp);
  }
  return {bases: [...bases].sort((a, b) => a - b), coverage};
}"""


def all_files(run: dict[str, Path]) -> list[Path]:
    return [run[k] for k in ("female", "female_index", "male", "male_index", "vcf", "vcf_index")]


def test_igv_colours_the_vcf_snps_only(igv_page, igv_run):
    status = open_files(igv_page, all_files(igv_run), "showing")
    assert "showing female, male, vcf" in status
    igv_page.only("chr1")
    female = igv_page.page.evaluate(MISMATCHES, "Female")
    # G at chr1:10 (0-based 9) is coloured; the C at chr1:20, not in the VCF, is not
    assert female == {"bases": [9], "coverage": [9]}
    assert igv_page.page.evaluate(MISMATCHES, "Male") == {"bases": [], "coverage": []}


def test_igv_without_vcf_colours_nothing(igv_page, igv_run):
    files = [igv_run[k] for k in ("female", "female_index", "male", "male_index")]
    status = open_files(igv_page, files, "showing")
    assert "open the VCF to colour its SNPs" in status
    igv_page.only("chr1")
    assert igv_page.page.evaluate(MISMATCHES, "Female") == {"bases": [], "coverage": []}


def test_igv_follows_the_plots_and_the_plots_follow_igv(igv_page, igv_run):
    open_files(igv_page, all_files(igv_run), "showing")
    assert "Select one contig" in igv_page.page.inner_text("#igv-panel")
    igv_page.only("chr1")
    assert igv_locus(igv_page) == ["chr1", 0, 50]
    igv_page.only("big")
    igv_page.page.fill("#region-start", "1001")
    igv_page.page.fill("#region-end", "3000")
    igv_page.page.click("#region-apply")
    igv_page.settle()
    assert igv_locus(igv_page) == ["big", 1000, 3000]
    # moving IGV moves the plots, and selects the contig shown in IGV
    igv_page.page.evaluate("window.pypsassIgv().updateLoci([{chr: 'chr2', start: 0, end: 30}])")
    igv_page.page.wait_for_timeout(600)
    assert igv_page.count() == 1
    assert igv_page.x_range() == [0.5, 30.5]
    igv_page.page.evaluate("window.pypsassIgv().updateLoci([{chr: 'big', start: 5000, end: 6000}])")
    igv_page.page.wait_for_timeout(600)
    assert igv_page.x_range() == [5000.5, 6000.5]
    assert igv_page.page.input_value("#region-start") == "5001"
    assert igv_locus(igv_page) == ["big", 5000, 6000]  # no ping-pong


def test_igv_shows_the_middle_of_wide_ranges(igv_page, igv_run):
    open_files(igv_page, all_files(igv_run), "showing")
    igv_page.only("big")
    assert igv_locus(igv_page) == ["big", 75_000, 125_000]
    assert "IGV shows the middle 50,000 bp" in igv_page.page.inner_text("#igv-panel")


def test_igv_needs_the_indexes(igv_page, igv_run):
    status = open_files(igv_page, [igv_run["female"], igv_run["male"]], "no index")
    assert "no index for female.bam" in status and "no index for male.bam" in status


def test_igv_files_are_matched_by_name(igv_page, igv_run):
    open_files(igv_page, all_files(igv_run), "showing")
    selects = igv_page.page.eval_on_selector_all(
        "#igv-assign .row",
        "rows => rows.map(r => [r.querySelector('span').textContent,"
        " r.querySelector('select').value])",
    )
    assert sorted(selects) == [
        ["female.bam", "female"], ["male.bam", "male"], ["pools.vcf.gz", "vcf"]
    ]  # fmt: skip


def test_dashboard_without_igv_has_no_panel(page):
    assert page.page.locator("#igv-panel").count() == 0


def test_igv_served_by_pypsass_view_shows_the_files_of_the_run(browser, igv_run):
    # without saved intervals the browser logs the 404 of their file as an error
    (igv_run["dashboard"].parent / "pypsass_intervals.bed").touch()
    url, stop = start_server(igv_run["dashboard"].parent)
    page = Page(browser, url + "/").ready()
    try:
        page.page.locator("#igv-run-files").wait_for(state="visible")
        page.page.wait_for_function(
            "document.getElementById('igv-status').textContent.includes('showing')"
        )
        status = page.page.inner_text("#igv-status")
        assert status.startswith("showing female, male, vcf (the files of the pypsass run)")
        page.only("chr1")
        assert igv_locus(page) == ["chr1", 0, 50]
        assert page.page.evaluate(MISMATCHES, "Female") == {"bases": [9], "coverage": [9]}
        assert page.errors == []
        assert page.requests and all(r.startswith(url + "/") for r in page.requests)
        assert any(r.endswith("/female.bam") for r in page.requests)
    finally:
        page.page.close()
        stop.set()


def test_igv_run_button_is_hidden_from_disk(igv_page):
    # opened from disk, the page cannot read the run's files: only the file picker is offered
    assert igv_page.page.locator("#igv-run-files").is_hidden()
    assert "Open the female and male BAM files" in igv_page.page.inner_text("#igv-status")


def y_axis_box(page, n: int = 0) -> dict:
    return page.plot(
        f"(() => {{ const a = g._fullLayout['yaxis{'' if n == 0 else n + 1}']; const b = g.getBoundingClientRect();"
        " return {x: b.left + 20, y: b.top + a._offset + a._length / 2}; })()"
    )


def test_relative_depth_defaults_to_0_6(page):
    page.metric("windows", "rel_depth_female").check()
    page.settle()
    ranges = page.plot(
        "Object.keys(g.layout).filter(k => k.startsWith('yaxis')).map(k =>"
        " [g.layout[k].title.text, g.layout[k].autorange, g.layout[k].range])"
    )
    depth = [r for r in ranges if "rel_depth_female" in r[0]]
    assert depth and depth[0][2] == [0, 6]
    assert all(r[1] for r in ranges if "rel_depth_" not in r[0] and "depth_ratio" not in r[0])


def test_y_axis_wheel_drag_and_reset(page):
    before = page.plot("g._fullLayout.yaxis.range.slice()")
    where = y_axis_box(page)
    page.page.mouse.move(where["x"], where["y"])
    page.page.mouse.wheel(0, 100)
    page.settle()
    after = page.plot("g._fullLayout.yaxis.range.slice()")
    assert after[1] - after[0] > before[1] - before[0]
    page.metric("windows", "avg_het_male").check()
    page.settle()
    assert page.plot("g._fullLayout.yaxis.range.slice()") == pytest.approx(after)
    page.page.mouse.move(where["x"], where["y"])
    page.page.mouse.down()
    page.page.mouse.move(where["x"], where["y"] + 30, steps=4)
    page.page.mouse.up()
    page.settle()
    panned = page.plot("g._fullLayout.yaxis.range.slice()")
    assert panned[0] != pytest.approx(after[0])
    assert panned[1] - panned[0] == pytest.approx(after[1] - after[0])
    page.page.mouse.dblclick(where["x"], where["y"])
    page.settle()
    assert page.plot("g._fullLayout.yaxis.range.slice()") == pytest.approx(before)


def test_every_metric_has_a_description(page):
    titles = page.page.evaluate(
        "[...document.querySelectorAll('#metric-list .row label')].map(l => [l.textContent, l.title])"
    )
    assert titles
    assert [name for name, title in titles if not title] == []


def test_alignment_bar_is_moved_with_the_mouse(page):
    bar = page.page.locator("#align-bar")
    assert not bar.is_visible()
    page.page.check("#bar-show")
    assert bar.is_visible()
    box = bar.bounding_box()
    page.page.mouse.move(box["x"] + 5, box["y"] + 100)
    page.page.mouse.down()
    page.page.mouse.move(box["x"] + 105, box["y"] + 100, steps=4)
    page.page.mouse.up()
    moved = bar.bounding_box()
    assert moved["x"] == pytest.approx(box["x"] + 100, abs=2)
    page.page.dblclick("#align-bar", position={"x": 5, "y": 100})
    assert bar.bounding_box()["x"] == pytest.approx(box["x"], abs=2)
    page.metric("windows", "avg_het_male").check()  # the bar stays through a redraw
    page.settle()
    assert bar.is_visible()


def test_posterior_tracks_group_xy_and_zw(browser, tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"Chr1": 20_000})
    table = pd.read_csv(windows, sep="\t")
    for model in ("freq", "depth", "joint"):
        table[f"post_{model}_xy"] = 0.9
        table[f"post_{model}_zw"] = 0.05
    table["depth_class"], table["sex_call"] = "normal", "xy_young"
    table.to_csv(windows, sep="\t", index=False)
    snps, indels, fst = snp_tables(tmp_path, "Chr1")
    render_dashboard(
        windows, snps, indels, fst, {"Chr1": (0, 20_000)}, tmp_path / "d.html",
        summary=None,
    )  # fmt: skip
    opened = Page(browser, tmp_path / "d.html").ready()
    tracks = ["posterior_frequency", "posterior_depth", "posterior_integrated"]
    # the integrated posterior is shown by default; add the two others
    assert [p for p in opened.plot(PANELS) if p.startswith("posterior")] == tracks[2:]
    for track in tracks[:2]:
        opened.metric("windows", track).check()
    opened.settle()
    panels = opened.plot(PANELS)
    assert [p for p in panels if p.startswith("posterior")] == tracks
    # the two columns of a track are one checkbox; the text columns are no metric
    labels = opened.page.locator("#metric-list .row label").all_inner_texts()
    assert set(tracks) <= {label.strip() for label in labels}
    assert not [x for x in labels if x.startswith("post_") or x in ("sex_call", "depth_class")]
    names = opened.plot("g.data.filter(d => d.showlegend).map(d => d.name)")
    assert [n for n in names if n in ("XY", "ZW")] == ["XY", "ZW"]
    series = opened.plot("g.data.filter(d => d.name === 'XY').map(d => d.y[0])")
    assert series == [0.9, 0.9, 0.9]
    untitled = opened.page.evaluate(
        "[...document.querySelectorAll('#metric-list .row label')]"
        ".filter(l => l.textContent.includes('posterior') && !l.title).length"
    )
    assert untitled == 0
    assert opened.errors == []
    opened.page.close()
