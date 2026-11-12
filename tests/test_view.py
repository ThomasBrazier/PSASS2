"""pypsass-view: the HTTP server of a run's dashboard and its BAM and VCF files."""

import json
import threading
import urllib.error
import urllib.request
from pathlib import Path

import pysam
import pytest

from pypsass.counts import InputError
from pypsass.view import FILES_NAME, main, make_server, write_dashboard_files

from .conftest import make_bam


def start_server(output_dir: Path) -> tuple[str, threading.Event]:
    """Serve ``output_dir`` on a free port; returns its URL and an event that stops it."""
    server = make_server(output_dir, "127.0.0.1", 0)
    server.timeout = 0.05
    stop = threading.Event()

    def serve() -> None:
        while not stop.is_set():
            server.handle_request()
        server.server_close()

    threading.Thread(target=serve, daemon=True).start()
    host, port = server.server_address[:2]
    return f"http://{host}:{port}", stop


VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=50>
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM
chr1\t10\t.\tA\tG\t.\t.\t.\tAD\t2,2\t4,0
"""


@pytest.fixture
def run(tmp_path) -> Path:
    """An output directory with a dashboard, and BAM and VCF files elsewhere."""
    data = tmp_path / "data"
    data.mkdir()
    female = make_bam(data / "female.bam", [("chr1", 0, "A" * 30, 60)])
    male = make_bam(data / "male.bam", [("chr1", 0, "A" * 30, 60)])
    (data / "pools.vcf").write_text(VCF)
    vcf = Path(pysam.tabix_index(str(data / "pools.vcf"), preset="vcf", force=True, csi=True))
    out = tmp_path / "out"
    out.mkdir()
    (out / "dashboard.html").write_text("<!doctype html><title>dashboard</title>")
    write_dashboard_files(out / FILES_NAME, female, male, vcf)
    (out / "windows.tsv").write_text("not served\n")
    return out


def get(url: str, headers: dict[str, str] | None = None, method: str = "GET"):
    request = urllib.request.Request(url, headers=headers or {}, method=method)
    with urllib.request.urlopen(request) as response:
        return response.status, dict(response.headers), response.read()


def test_dashboard_files_lists_the_files_and_their_indexes(run):
    listed = json.loads((run / FILES_NAME).read_text())
    data = run.parent / "data"
    assert listed == {
        "female": {"data": str(data / "female.bam"), "index": str(data / "female.bam.bai")},
        "male": {"data": str(data / "male.bam"), "index": str(data / "male.bam.bai")},
        "vcf": {"data": str(data / "pools.vcf.gz"), "index": str(data / "pools.vcf.gz.csi")},
    }


def test_files_without_index_are_left_out(tmp_path, caplog):
    vcf = tmp_path / "plain.vcf"
    vcf.write_text(VCF)
    female = make_bam(tmp_path / "f.bam", [("chr1", 0, "A" * 10, 60)])
    with caplog.at_level("WARNING", logger="pypsass"):
        write_dashboard_files(tmp_path / FILES_NAME, female, female, vcf)
    assert set(json.loads((tmp_path / FILES_NAME).read_text())) == {"female", "male"}
    assert "plain.vcf has no index" in caplog.text


def test_serves_the_dashboard_and_the_manifest(run):
    url, stop = start_server(run)
    try:
        status, headers, body = get(url + "/")
        assert status == 200 and b"<title>dashboard" in body
        assert headers["Content-Type"].startswith("text/html")
        _, _, body = get(url + "/files.json")
        manifest = json.loads(body)
        assert manifest["female"] == {
            "name": "female.bam",
            "url": "files/female/female.bam",
            "index": "files/female_index/female.bam.bai",
        }
        assert manifest["vcf"]["index"] == "files/vcf_index/pools.vcf.gz.csi"
        assert manifest["problems"] == []
    finally:
        stop.set()


def test_serves_byte_ranges(run):
    url, stop = start_server(run)
    bam = (run.parent / "data" / "female.bam").read_bytes()
    try:
        status, headers, body = get(url + "/files/female/female.bam", {"Range": "bytes=10-19"})
        assert status == 206 and body == bam[10:20]
        assert headers["Content-Range"] == f"bytes 10-19/{len(bam)}"
        _, _, body = get(url + "/files/female/female.bam", {"Range": "bytes=-5"})
        assert body == bam[-5:]
        _, _, body = get(url + "/files/female/female.bam", {"Range": f"bytes=5-{len(bam) + 100}"})
        assert body == bam[5:]
        status, headers, body = get(url + "/files/female/female.bam")
        assert status == 200 and body == bam and headers["Accept-Ranges"] == "bytes"
        status, headers, body = get(url + "/files/female/female.bam", method="HEAD")
        assert status == 200 and body == b"" and headers["Content-Length"] == str(len(bam))
        with pytest.raises(urllib.error.HTTPError) as error:
            get(url + "/files/female/female.bam", {"Range": f"bytes={len(bam)}-"})
        assert error.value.code == 416
    finally:
        stop.set()


@pytest.mark.parametrize(
    "path",
    [
        "/windows.tsv",  # in the output directory, but not listed
        "/files/female/male.bam",
        "/files/female/../../data/female.bam",
        "/files/female/%2e%2e/female.bam",
        "/dashboard_files.json",  # holds absolute paths
        "/etc/hosts",
    ],
)
def test_serves_nothing_else(run, path):
    url, stop = start_server(run)
    try:
        with pytest.raises(urllib.error.HTTPError) as error:
            get(url + path)
        assert error.value.code == 404
    finally:
        stop.set()


def test_moved_files_are_reported(run):
    (run.parent / "data" / "male.bam").rename(run.parent / "data" / "elsewhere.bam")
    url, stop = start_server(run)
    try:
        manifest = json.loads(get(url + "/files.json")[2])
        assert "male" not in manifest and "female" in manifest
        assert "male.bam not found" in manifest["problems"][0]
    finally:
        stop.set()


def test_needs_a_run_with_a_dashboard(tmp_path, capsys):
    with pytest.raises(InputError, match="dashboard.html not found"):
        make_server(tmp_path, "127.0.0.1", 0)
    assert main([str(tmp_path), "--port", "0"]) == 1
    assert "dashboard.html not found" in capsys.readouterr().err


def test_pypsass_view_flag_takes_an_optional_port():
    from pypsass.cli import build_parser

    required = ["--vcf", "v", "--female-sample", "f", "--male-sample", "m",
                "--female-bam", "f.bam", "--male-bam", "m.bam"]  # fmt: skip
    assert build_parser().parse_args(required).view is None
    assert build_parser().parse_args([*required, "--view"]).view == 8765
    assert build_parser().parse_args([*required, "--view", "9000"]).view == 9000
