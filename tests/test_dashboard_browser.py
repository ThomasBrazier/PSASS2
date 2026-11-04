"""The controls of the dashboard, in a real browser. Skipped without R, playwright or a browser."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pypsass.figures import render_dashboard

from .test_figures import needs_r, snp_tables, window_table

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
            instance = playwright.chromium.launch(args=WEBGL)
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
    snps, fst = snp_tables(tmp, "Chr1")
    snp_rows = pd.read_csv(snps, sep="\t", keep_default_na=False)
    snp_rows.loc[snp_rows["pos"] > 5, "pool"] = "male"
    snp_rows.to_csv(snps, sep="\t", index=False)
    output = tmp / "dashboard.html"
    bounds = {name: (0, length) for name, length in LENGTHS.items()}
    render_dashboard(windows, snps, fst, bounds, output)
    return output


class Page:
    """An opened dashboard, recording its errors and any network request."""

    def __init__(self, browser, path: Path):
        self.page = browser.new_page(viewport={"width": 1200, "height": 900})
        self.errors: list[str] = []
        self.requests: list[str] = []
        self.page.on("pageerror", lambda e: self.errors.append(str(e)))
        self.page.on("console", lambda m: self.errors.append(m.text) if m.type == "error" else None)
        self.page.on(
            "request",
            lambda r: self.requests.append(r.url) if not r.url.startswith("file:") else None,
        )
        self.page.goto(f"file://{path}")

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
        rows = self.page.locator(f"#metric-list h3:has-text('{group}') ~ .row")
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


def test_defaults(page):
    assert page.plot(PANELS) == ["fst", "female_snps", "male_snps", "depth_ratio_log2"]
    assert page.count() == len(LENGTHS)
    assert page.plot("g.layout.xaxis.anchor") == "y4"  # the axis is under the last panel
    assert page.plot("g.data.map(d => d.marker.color)") == [
        "#222222",
        "#D55E00",
        "#0072B2",
        "#222222",
    ]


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
    assert page.plot("g.data[0].text[0]").startswith("NA:")
    assert page.x_range() == [0, LENGTHS["NA"]]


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
    page.metric("windows", "pi_male").check()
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
    page.metric("windows", "pi_male").check()
    page.settle()
    assert page.x_range()[1] == pytest.approx(0.4 * total, abs=0.03 * total)
    page.double_click()
    assert page.x_range() == [0, total]


def test_metric_groups(page):
    groups = page.page.locator("#metric-list h3").all_inner_texts()
    assert groups == ["windows.tsv", "pool_specific_snps.tsv", "fst_sites.tsv"]
    before = page.plot("g.data.length")
    page.metric("pool_specific_snps", "freq_female").check()
    page.settle()
    assert page.plot("g.data.length") == before + 2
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


def test_missing_values_are_gaps(page):
    page.only("Chr2")
    values = page.plot("g.data[0].y")
    assert values[:9] == [None] * 9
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
    snps, fst = snp_tables(tmp_path, name)
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, fst, {name: (0, 5000), "c": (0, 5000)}, output)
    opened = Page(browser, output).ready()
    assert opened.errors == []
    labels = opened.page.locator("#contig-list label span").all_inner_texts()
    assert labels == [name, "c"]  # as text, not as HTML
    assert opened.page.locator("#contig-list b").count() == 0
    opened.page.close()


def test_rows_left_out_are_stated(browser, tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"c": 9000})
    snps, fst = snp_tables(tmp_path)
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, fst, {"c": (0, 9000)}, output, max_rows=3, max_windows=4)
    opened = Page(browser, output).ready()
    notices = opened.page.locator("#notices p").all_inner_texts()
    assert len(notices) == 3
    assert notices[0].startswith("windows.tsv: showing 4 of 9 rows")
    assert notices[2].startswith("fst_sites.tsv: showing 3 of 10 rows (the highest Fst)")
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
    snps, fst = snp_tables(tmp_path, "s0")
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, fst, {n: (0, ln) for n, ln in lengths.items()}, output)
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
