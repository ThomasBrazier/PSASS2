"""``pypsass-view``: serve a run's dashboard with its BAM and VCF files, for the IGV panel.

A page opened from disk cannot read files by their path, and its file picker shows the files of the
computer running the browser (not those of a server or dev container). Served by this command, the
dashboard loads the run's files with one click, and keeps its saved intervals in the run's
``pypsass_intervals.bed`` (the one file the server writes). Only the dashboard, that file and the
files listed in ``dashboard_files.json`` are served, by default to this computer only. igv.js reads BAM and VCF
files by byte ranges, so HTTP range requests are supported.
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
import webbrowser
from collections.abc import Sequence
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit

from .counts import InputError

log = logging.getLogger("pypsass")

DASHBOARD_NAME = "dashboard.html"
FILES_NAME = "dashboard_files.json"
INTERVALS_NAME = "pypsass_intervals.bed"  # the dashboard's saved intervals, read and written by it
_MAX_INTERVALS_BYTES = 1 << 20
DEFAULT_PORT = 8765
_CHUNK = 1 << 20
_RANGE = re.compile(r"bytes=(\d*)-(\d*)$")
_ROLES = ("female", "male", "vcf")


def _index_of(path: Path, suffixes: Sequence[str]) -> Path | None:
    """The index of a BAM or VCF file: ``x.bam.bai``, ``x.bai``, ``x.vcf.gz.tbi``, ..."""
    for suffix in suffixes:
        for candidate in (Path(str(path) + suffix), path.with_suffix(suffix)):
            if candidate.is_file():
                return candidate
    return None


def write_dashboard_files(path: Path, female_bam: Path, male_bam: Path, vcf: Path) -> None:
    """Write the absolute paths of the run's BAM and VCF files and of their indexes.

    A file without an index is left out, with a warning: igv.js reads them by regions.
    """
    files: dict[str, dict[str, str]] = {}
    for role, data, suffixes in (
        ("female", female_bam, (".bai", ".csi")),
        ("male", male_bam, (".bai", ".csi")),
        ("vcf", vcf, (".tbi", ".csi")),
    ):
        index = _index_of(data, suffixes)
        if index is None:
            log.warning(
                "%s has no index (%s): the dashboard's IGV panel will not show it",
                data, " or ".join(suffixes),
            )  # fmt: skip
            continue
        files[role] = {"data": str(data.resolve()), "index": str(index.resolve())}
    path.write_text(json.dumps(files, indent=2) + "\n")


def _routes(output_dir: Path) -> tuple[dict[str, Path], dict[str, object]]:
    """URL paths to serve, and the manifest the dashboard reads (``files.json``)."""
    dashboard = output_dir / DASHBOARD_NAME
    listing = output_dir / FILES_NAME
    for required in (dashboard, listing):
        if not required.is_file():
            raise InputError(
                f"{required} not found: give the output directory of a pypsass run with figures"
            )
    try:
        listed = json.loads(listing.read_text())
    except (OSError, ValueError) as exc:
        raise InputError(f"cannot read {listing}: {exc}") from exc
    routes = {"/": dashboard, "/" + DASHBOARD_NAME: dashboard}
    manifest: dict[str, object] = {}
    problems = []
    for role in _ROLES:
        entry = listed.get(role)
        if not entry:
            continue
        data, index = Path(entry["data"]), Path(entry["index"])
        missing = [str(p) for p in (data, index) if not p.is_file()]
        if missing:
            problems.append(f"{', '.join(missing)} not found (moved since the run?)")
            log.warning("not serving the %s files: %s not found", role, ", ".join(missing))
            continue
        url = f"files/{role}/{quote(data.name)}"
        index_url = f"files/{role}_index/{quote(index.name)}"
        routes["/" + url] = data
        routes["/" + index_url] = index
        manifest[role] = {"name": data.name, "url": url, "index": index_url}
    manifest["problems"] = problems
    return routes, manifest


def _content_type(path: Path) -> str:
    if path.suffix == ".html":
        return "text/html; charset=utf-8"
    return "application/octet-stream"


def make_server(
    output_dir: Path, host: str = "127.0.0.1", port: int = DEFAULT_PORT
) -> ThreadingHTTPServer:
    """An HTTP server of the dashboard and its files (``port=0`` picks a free port)."""
    routes, manifest = _routes(output_dir)
    manifest_body = json.dumps(manifest).encode()
    intervals = output_dir / INTERVALS_NAME

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:  # noqa: N802 (http.server's naming)
            self._serve(with_body=True)

        def do_HEAD(self) -> None:  # noqa: N802
            self._serve(with_body=False)

        def do_PUT(self) -> None:  # noqa: N802
            """Save the dashboard's intervals: the only file this server writes."""
            if unquote(urlsplit(self.path).path) != "/" + INTERVALS_NAME:
                self.send_error(HTTPStatus.NOT_FOUND)
                return
            origin = self.headers.get("Origin")
            if origin and urlsplit(origin).netloc != self.headers.get("Host"):
                self.send_error(HTTPStatus.FORBIDDEN)  # a page of another site
                return
            try:
                length = int(self.headers.get("Content-Length", ""))
            except ValueError:
                self.send_error(HTTPStatus.LENGTH_REQUIRED)
                return
            if not 0 <= length <= _MAX_INTERVALS_BYTES:
                self.send_error(HTTPStatus.REQUEST_ENTITY_TOO_LARGE)
                return
            body = self.rfile.read(length)
            temporary = intervals.with_name(intervals.name + ".tmp")
            try:
                temporary.write_bytes(body)
                temporary.replace(intervals)
            except OSError as exc:
                log.warning("cannot write %s: %s", intervals, exc)
                self.send_error(HTTPStatus.INTERNAL_SERVER_ERROR)
                return
            self.send_response(HTTPStatus.NO_CONTENT)
            self.send_header("Cache-Control", "no-store")
            self.end_headers()

        def log_message(self, format: str, *args: object) -> None:  # noqa: A002
            log.debug("pypsass-view: " + format, *args)

        def _serve(self, with_body: bool) -> None:
            path = unquote(urlsplit(self.path).path)
            try:
                if path == "/files.json":
                    self._send_bytes(manifest_body, "application/json", with_body)
                elif path == "/" + INTERVALS_NAME and intervals.is_file():
                    self._send_bytes(intervals.read_bytes(), "text/plain; charset=utf-8", with_body)
                elif path in routes:
                    self._send_file(routes[path], with_body)
                else:
                    self.send_error(HTTPStatus.NOT_FOUND)
            except (BrokenPipeError, ConnectionResetError):
                pass  # igv.js cancels the reads it no longer needs

        def _send_bytes(self, body: bytes, content_type: str, with_body: bool) -> None:
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            if with_body:
                self.wfile.write(body)

        def _send_file(self, file: Path, with_body: bool) -> None:
            size = file.stat().st_size
            start, end = 0, size - 1
            status = HTTPStatus.OK
            requested = self.headers.get("Range")
            if requested:
                match = _RANGE.match(requested.strip())
                if match is None or match.groups() == ("", ""):
                    self.send_error(HTTPStatus.REQUESTED_RANGE_NOT_SATISFIABLE)
                    return
                first, last = match.groups()
                if first:
                    start, end = int(first), min(int(last), size - 1) if last else size - 1
                else:  # the last bytes
                    start = max(size - int(last), 0)
                if start >= size or start > end:
                    self.send_response(HTTPStatus.REQUESTED_RANGE_NOT_SATISFIABLE)
                    self.send_header("Content-Range", f"bytes */{size}")
                    self.end_headers()
                    return
                status = HTTPStatus.PARTIAL_CONTENT
            self.send_response(status)
            self.send_header("Content-Type", _content_type(file))
            self.send_header("Content-Length", str(end - start + 1))
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("Cache-Control", "no-store")
            if status == HTTPStatus.PARTIAL_CONTENT:
                self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
            self.end_headers()
            if not with_body:
                return
            with file.open("rb") as fh:
                fh.seek(start)
                left = end - start + 1
                while left > 0:
                    chunk = fh.read(min(_CHUNK, left))
                    if not chunk:
                        break
                    self.wfile.write(chunk)
                    left -= len(chunk)

    server = ThreadingHTTPServer((host, port), Handler)
    server.daemon_threads = True
    return server


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pypsass-view",
        description="Serve a pypsass run's dashboard with its BAM and VCF files, so that the "
        "dashboard's IGV panel can show the reads.",
    )
    p.add_argument("output_dir", type=Path, help="output directory of a pypsass run (with figures)")
    p.add_argument(
        "--host",
        default="127.0.0.1",
        help="address to serve on (default: %(default)s, this computer only; 0.0.0.0 for the "
        "whole network)",
    )
    p.add_argument("--port", type=int, default=DEFAULT_PORT, help="default: %(default)s")
    p.add_argument("--open", action="store_true", help="open the dashboard in a web browser")
    return p


def serve(
    output_dir: Path, host: str = "127.0.0.1", port: int = DEFAULT_PORT, open_browser: bool = False
) -> int:
    """Serve the dashboard of ``output_dir`` until Ctrl-C; the exit status."""
    try:
        server = make_server(output_dir, host, port)
    except InputError as exc:
        print(f"pypsass-view: error: {exc}", file=sys.stderr)
        return 1
    except OSError as exc:
        print(f"pypsass-view: error: cannot serve on {host}:{port}: {exc}", file=sys.stderr)
        return 1
    bound, bound_port = str(server.server_address[0]), server.server_address[1]
    shown = "127.0.0.1" if bound in ("0.0.0.0", "") else bound
    url = f"http://{shown}:{bound_port}/"
    print(f"pypsass-view: serving {output_dir / DASHBOARD_NAME} at {url} (Ctrl-C to stop)",
          file=sys.stderr)  # fmt: skip
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="pypsass-view: %(message)s", stream=sys.stderr)
    return serve(args.output_dir, args.host, args.port, args.open)


if __name__ == "__main__":
    sys.exit(main())
