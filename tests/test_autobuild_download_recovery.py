import hashlib
import json
import os
import shutil
import socket
import subprocess
import sys
import threading
from contextlib import suppress
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import httpx
import pytest

from glycornascout.autobuild import (
    AutoBuildManager,
    AutoBuildPlan,
    SourcePlanItem,
    resolve_species,
)
from glycornascout.errors import ReferenceError
from glycornascout.http_download import DownloadPolicy


@pytest.fixture(autouse=True)
def isolated_download_cache(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv("GLYCORNASCOUT_DOWNLOAD_CACHE", str(tmp_path / "download-cache"))
    monkeypatch.setattr("glycornascout.autobuild._download_sleep", lambda _: None)


def _plan(
    tmp_path: Path,
    payload: bytes,
    *,
    url: str = "https://example.invalid/genome.fa",
    expected_sha256: str | None = None,
) -> AutoBuildPlan:
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa",
        "FASTA",
        [url],
        sha256=expected_sha256
        if expected_sha256 is not None
        else hashlib.sha256(payload).hexdigest(),
        filenames=["genome.fa"],
    )
    return AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        tmp_path / "reference",
        [source],
    )


def _patch_transport(monkeypatch, handler) -> None:
    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler), **kwargs),
    )


class _BrokenStream(httpx.SyncByteStream):
    def __init__(self, payload: bytes, split: int) -> None:
        self.payload = payload
        self.split = split

    def __iter__(self):
        yield self.payload[: self.split]
        raise httpx.ReadError("connection closed")


def test_retry_after_and_exponential_backoff_are_recorded(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b">genome\nACGT\n"
    responses = [
        httpx.Response(429, headers={"Retry-After": "2"}),
        httpx.Response(503, headers={"Retry-After": "1"}),
        httpx.Response(
            200,
            headers={"Content-Length": str(len(payload)), "ETag": '"v1"'},
            content=payload,
        ),
    ]
    sleeps: list[float] = []
    monkeypatch.setattr("glycornascout.autobuild._download_sleep", sleeps.append)
    monkeypatch.setattr(
        "glycornascout.autobuild.DOWNLOAD_POLICY",
        DownloadPolicy(
            max_attempts=3,
            max_no_progress_attempts=3,
            max_elapsed_seconds=60.0,
            backoff_base_seconds=5.0,
            backoff_max_seconds=10.0,
        ),
    )
    calls = 0

    def handler(_: httpx.Request) -> httpx.Response:
        nonlocal calls
        response = responses[calls]
        calls += 1
        return response

    _patch_transport(monkeypatch, handler)
    mapping = AutoBuildManager(object()).download_plan(_plan(tmp_path, payload))
    target = mapping["source__genome"]
    assert target.read_bytes() == payload
    assert len(sleeps) == 2
    assert sleeps[0] >= 2.0
    assert sleeps[1] >= 1.0
    provenance = json.loads(
        target.with_name(f"{target.name}.source.json").read_text(encoding="utf-8")
    )
    attempts = provenance["download"]["attempts"]
    assert [row["status_code"] for row in attempts[:3]] == [429, 503, 200]
    assert attempts[0]["retry_after_seconds"] == 2.0
    assert attempts[1]["retry_after_seconds"] == 1.0
    assert attempts[0]["delay_seconds"] == sleeps[0]
    assert attempts[1]["delay_seconds"] == sleeps[1]


def test_missing_strong_validator_restarts_without_range(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b"0123456789"
    split = 4
    ranges: list[str | None] = []

    def handler(request: httpx.Request) -> httpx.Response:
        ranges.append(request.headers.get("Range"))
        if len(ranges) == 1:
            return httpx.Response(
                200,
                headers={"Content-Length": str(len(payload)), "ETag": 'W/"weak"'},
                stream=_BrokenStream(payload, split),
            )
        return httpx.Response(
            200,
            headers={"Content-Length": str(len(payload)), "ETag": '"strong"'},
            content=payload,
        )

    _patch_transport(monkeypatch, handler)
    target = AutoBuildManager(object()).download_plan(_plan(tmp_path, payload))["source__genome"]
    assert target.read_bytes() == payload
    assert ranges == [None, None]


@pytest.mark.parametrize("mode", ["etag", "content-range", "range-ignored"])
def test_changed_object_or_bad_range_safely_restarts(
    tmp_path: Path,
    monkeypatch,
    mode: str,
) -> None:
    payload = b"abcdefghijklmnopqrstuvwxyz"
    split = 6
    requests: list[tuple[str | None, str | None]] = []

    def handler(request: httpx.Request) -> httpx.Response:
        byte_range = request.headers.get("Range")
        if_range = request.headers.get("If-Range")
        requests.append((byte_range, if_range))
        if len(requests) == 1:
            return httpx.Response(
                200,
                headers={"Content-Length": str(len(payload)), "ETag": '"v1"'},
                stream=_BrokenStream(payload, split),
            )
        if len(requests) == 2:
            assert byte_range == f"bytes={split}-{len(payload) - 1}"
            assert if_range == '"v1"'
            if mode == "range-ignored":
                return httpx.Response(
                    200,
                    headers={"Content-Length": str(len(payload)), "ETag": '"v1"'},
                    content=payload,
                )
            if mode == "etag":
                return httpx.Response(
                    206,
                    headers={
                        "Content-Range": f"bytes {split}-{len(payload) - 1}/{len(payload)}",
                        "Content-Length": str(len(payload) - split),
                        "ETag": '"v2"',
                    },
                    content=payload[split:],
                )
            return httpx.Response(
                206,
                headers={
                    "Content-Range": f"bytes {split + 1}-{len(payload) - 1}/{len(payload)}",
                    "Content-Length": str(len(payload) - split - 1),
                    "ETag": '"v1"',
                },
                content=payload[split + 1 :],
            )
        return httpx.Response(
            200,
            headers={"Content-Length": str(len(payload)), "ETag": '"v2"'},
            content=payload,
        )

    _patch_transport(monkeypatch, handler)
    target = AutoBuildManager(object()).download_plan(_plan(tmp_path, payload))["source__genome"]
    assert target.read_bytes() == payload
    if mode == "range-ignored":
        assert requests == [
            (None, None),
            (f"bytes={split}-{len(payload) - 1}", '"v1"'),
        ]
    else:
        assert len(requests) == 3
        assert requests[2] == (None, None)


def test_http_416_with_incomplete_partial_restarts_from_zero(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b"abcdefghijklmnopqrstuvwxyz"
    split = 5
    ranges: list[str | None] = []

    def handler(request: httpx.Request) -> httpx.Response:
        byte_range = request.headers.get("Range")
        ranges.append(byte_range)
        if len(ranges) == 1:
            return httpx.Response(
                200,
                headers={"Content-Length": str(len(payload)), "ETag": '"v1"'},
                stream=_BrokenStream(payload, split),
            )
        if len(ranges) == 2:
            assert byte_range == f"bytes={split}-{len(payload) - 1}"
            return httpx.Response(
                416,
                headers={"Content-Range": f"bytes */{len(payload)}"},
            )
        return httpx.Response(
            200,
            headers={"Content-Length": str(len(payload)), "ETag": '"v1"'},
            content=payload,
        )

    _patch_transport(monkeypatch, handler)
    target = AutoBuildManager(object()).download_plan(_plan(tmp_path, payload))["source__genome"]
    assert target.read_bytes() == payload
    assert ranges == [None, f"bytes={split}-{len(payload) - 1}", None]


def test_final_checksum_failure_never_publishes_or_keeps_partial(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b">genome\nACGT\n"
    plan = _plan(tmp_path, payload, expected_sha256="0" * 64)

    def handler(_: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200,
            headers={"Content-Length": str(len(payload)), "ETag": '"v1"'},
            content=payload,
        )

    _patch_transport(monkeypatch, handler)
    with pytest.raises(ReferenceError, match="SHA-256 mismatch"):
        AutoBuildManager(object()).download_plan(plan)
    assert not (plan.output_dir / "source-download.json").exists()
    assert not list((tmp_path / "download-cache").rglob("*.part"))
    assert not list((tmp_path / "download-cache").rglob("genome.fa"))


def test_permanent_http_error_is_not_retried(
    tmp_path: Path,
    monkeypatch,
) -> None:
    calls = 0

    def handler(_: httpx.Request) -> httpx.Response:
        nonlocal calls
        calls += 1
        return httpx.Response(404)

    _patch_transport(monkeypatch, handler)
    with pytest.raises(ReferenceError, match="HTTP 404"):
        AutoBuildManager(object()).download_plan(_plan(tmp_path, b"payload"))
    assert calls == 1


def test_local_cache_io_error_is_translated_to_domain_error(
    tmp_path: Path,
    monkeypatch,
) -> None:
    blocker = tmp_path / "not-a-directory"
    blocker.write_text("occupied", encoding="utf-8")
    monkeypatch.setenv("GLYCORNASCOUT_DOWNLOAD_CACHE", str(blocker / "cache"))

    def handler(_: httpx.Request) -> httpx.Response:
        raise AssertionError("network should not be reached")

    _patch_transport(monkeypatch, handler)
    with pytest.raises(ReferenceError, match="Local I/O error"):
        AutoBuildManager(object()).download_plan(_plan(tmp_path, b"payload"))


def test_independent_processes_resume_from_confirmed_strong_etag_offset(
    tmp_path: Path,
) -> None:
    payload = b">genome\n" + b"ACGT" * 8192 + b"\n"
    split = 32768
    requests: list[tuple[str | None, str | None]] = []

    class Handler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, _format: str, *_args: object) -> None:
            return

        def do_GET(self) -> None:
            byte_range = self.headers.get("Range")
            if_range = self.headers.get("If-Range")
            requests.append((byte_range, if_range))
            if len(requests) == 1:
                self.send_response(200)
                self.send_header("Content-Length", str(len(payload)))
                self.send_header("ETag", '"cross-process-v1"')
                self.send_header("Connection", "close")
                self.end_headers()
                self.wfile.write(payload[:split])
                self.wfile.flush()
                self.close_connection = True
                with suppress(OSError):
                    self.connection.shutdown(socket.SHUT_RDWR)
                self.connection.close()
                return
            if (
                byte_range == f"bytes={split}-{len(payload) - 1}"
                and if_range == '"cross-process-v1"'
            ):
                self.send_response(206)
                self.send_header(
                    "Content-Range",
                    f"bytes {split}-{len(payload) - 1}/{len(payload)}",
                )
                self.send_header("Content-Length", str(len(payload) - split))
                self.send_header("ETag", '"cross-process-v1"')
                self.send_header("Connection", "close")
                self.end_headers()
                self.wfile.write(payload[split:])
                self.wfile.flush()
                self.close_connection = True
                return
            self.send_response(400)
            self.send_header("Content-Length", "0")
            self.end_headers()
            self.close_connection = True

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    url = f"http://127.0.0.1:{server.server_address[1]}/genome.fa"
    output = tmp_path / "reference-first"
    second_output = tmp_path / "reference-second"
    cache = tmp_path / "download-cache"
    repo_root = Path(__file__).parents[1]
    child = """
import hashlib
import os
import sys
from pathlib import Path
from glycornascout import autobuild
from glycornascout.autobuild import AutoBuildManager, AutoBuildPlan, SourcePlanItem, resolve_species
from glycornascout.http_download import DownloadPolicy

payload = b">genome\\n" + b"ACGT" * 8192 + b"\\n"
source = SourcePlanItem(
    "genome", "source__genome", "genome.fa", "FASTA", [os.environ["TEST_URL"]],
    sha256=hashlib.sha256(payload).hexdigest(), filenames=["genome.fa"],
)
plan = AutoBuildPlan(
    "MERR-HRP-seq", resolve_species("human"), "GRCh38",
    Path(os.environ["TEST_OUTPUT"]), [source],
)
autobuild.DOWNLOAD_POLICY = DownloadPolicy(
    max_attempts=int(os.environ["TEST_ATTEMPTS"]),
    max_no_progress_attempts=int(os.environ["TEST_NO_PROGRESS"]),
    max_elapsed_seconds=30.0,
    backoff_base_seconds=0.0,
    backoff_max_seconds=0.0,
)
try:
    AutoBuildManager(object()).download_plan(plan)
except Exception as error:
    print(type(error).__name__ + ": " + str(error), file=sys.stderr)
    raise SystemExit(1)
"""
    env = {
        **os.environ,
        "PYTHONPATH": str(repo_root / "src"),
        "GLYCORNASCOUT_DOWNLOAD_CACHE": str(cache),
        "TEST_URL": url,
        "TEST_OUTPUT": str(output),
    }
    try:
        first = subprocess.run(
            [sys.executable, "-c", child],
            cwd=tmp_path,
            env={**env, "TEST_ATTEMPTS": "1", "TEST_NO_PROGRESS": "1"},
            capture_output=True,
            text=True,
            timeout=30,
        )
        assert first.returncode == 1
        assert "Download failed" in first.stderr
        assert not output.exists()
        part_files = list(cache.rglob("*.part"))
        assert any(path.stat().st_size == split for path in part_files)
        states = list(cache.rglob("*.part.json"))
        assert states
        state = json.loads(states[0].read_text(encoding="utf-8"))
        assert state["etag"] == '"cross-process-v1"'
        assert state["total_bytes"] == len(payload)
        assert state["offset"] == split

        second = subprocess.run(
            [sys.executable, "-c", child],
            cwd=tmp_path,
            env={
                **env,
                "TEST_ATTEMPTS": "4",
                "TEST_NO_PROGRESS": "4",
                "TEST_OUTPUT": str(second_output),
            },
            capture_output=True,
            text=True,
            timeout=30,
        )
        assert second.returncode == 0, second.stderr
        assert not output.exists()
        installed = list((second_output / "source").rglob("genome.fa"))
        assert len(installed) == 1
        assert installed[0].read_bytes() == payload
        assert requests == [
            (None, None),
            (f"bytes={split}-{len(payload) - 1}", '"cross-process-v1"'),
        ]
        verified_parts = list(cache.rglob("*.part"))
        assert any(path.stat().st_size == len(payload) for path in verified_parts)
        state = json.loads(next(cache.rglob("*.part.json")).read_text(encoding="utf-8"))
        assert state["status"] == "verified"
        assert state["verified_sha256"] == hashlib.sha256(payload).hexdigest()
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=5)


def test_failed_transaction_reuses_verified_source_and_resumes_second(
    tmp_path: Path,
    monkeypatch,
) -> None:
    first_payload = b">genome\nACGT\n"
    second_payload = b">annotation\n" + b"G" * 20 + b"\n"
    split = 7
    first_source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa",
        "FASTA",
        ["https://example.invalid/genome.fa"],
        sha256=hashlib.sha256(first_payload).hexdigest(),
        filenames=["genome.fa"],
    )
    second_source = SourcePlanItem(
        "annotation",
        "source__annotation",
        "annotation.gff",
        "GFF",
        ["https://example.invalid/annotation.gff"],
        sha256=hashlib.sha256(second_payload).hexdigest(),
        filenames=["annotation.gff"],
    )
    output = tmp_path / "reference"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [first_source, second_source],
    )
    calls = {"genome": 0, "annotation": 0}
    annotation_ranges: list[tuple[str | None, str | None]] = []
    offline = False

    def handler(request: httpx.Request) -> httpx.Response:
        if offline:
            raise AssertionError("verified cache should avoid network access")
        if request.url.path == "/genome.fa":
            calls["genome"] += 1
            return httpx.Response(
                200,
                headers={
                    "Content-Length": str(len(first_payload)),
                    "ETag": '"genome-v1"',
                },
                content=first_payload,
            )
        calls["annotation"] += 1
        byte_range = request.headers.get("Range")
        if_range = request.headers.get("If-Range")
        annotation_ranges.append((byte_range, if_range))
        if byte_range is None:
            return httpx.Response(
                200,
                headers={
                    "Content-Length": str(len(second_payload)),
                    "ETag": '"annotation-v1"',
                },
                stream=_BrokenStream(second_payload, split),
            )
        assert byte_range == f"bytes={split}-{len(second_payload) - 1}"
        assert if_range == '"annotation-v1"'
        return httpx.Response(
            206,
            headers={
                "Content-Range": (f"bytes {split}-{len(second_payload) - 1}/{len(second_payload)}"),
                "Content-Length": str(len(second_payload) - split),
                "ETag": '"annotation-v1"',
            },
            content=second_payload[split:],
        )

    _patch_transport(monkeypatch, handler)
    monkeypatch.setattr(
        "glycornascout.autobuild.DOWNLOAD_POLICY",
        DownloadPolicy(
            max_attempts=1,
            max_no_progress_attempts=1,
            max_elapsed_seconds=30.0,
            backoff_base_seconds=0.0,
            backoff_max_seconds=0.0,
        ),
    )
    manager = AutoBuildManager(object())
    with pytest.raises(ReferenceError, match="Download failed"):
        manager.download_plan(plan)
    assert not output.exists()
    assert calls == {"genome": 1, "annotation": 1}
    cache = tmp_path / "download-cache"
    states = [json.loads(path.read_text(encoding="utf-8")) for path in cache.rglob("*.part.json")]
    by_source = {row["source_id"]: row for row in states}
    assert by_source["genome"]["status"] == "verified"
    assert by_source["genome"]["verified_sha256"] == hashlib.sha256(first_payload).hexdigest()
    assert by_source["annotation"]["status"] == "failed"
    assert by_source["annotation"]["offset"] == split
    assert any(path.stat().st_size == len(first_payload) for path in cache.rglob("*.part"))

    monkeypatch.setattr(
        "glycornascout.autobuild.DOWNLOAD_POLICY",
        DownloadPolicy(
            max_attempts=4,
            max_no_progress_attempts=4,
            max_elapsed_seconds=30.0,
            backoff_base_seconds=0.0,
            backoff_max_seconds=0.0,
        ),
    )
    mapping = manager.download_plan(plan)
    assert calls == {"genome": 1, "annotation": 2}
    assert annotation_ranges == [
        (None, None),
        (f"bytes={split}-{len(second_payload) - 1}", '"annotation-v1"'),
    ]
    assert mapping["source__genome"].read_bytes() == first_payload
    assert mapping["source__annotation"].read_bytes() == second_payload

    shutil.rmtree(output)
    offline = True
    restored = manager.download_plan(plan, allow_network=False)
    assert calls == {"genome": 1, "annotation": 2}
    assert restored["source__genome"].read_bytes() == first_payload
    assert restored["source__annotation"].read_bytes() == second_payload


def test_verified_complete_cache_without_etag_reuses_offline(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b"# assembly report\n" + b"A" * 128 + b"\n"
    split = 11
    source = SourcePlanItem(
        "assembly-report",
        "source__assembly-report",
        "assembly-report.txt",
        "TXT",
        ["https://example.invalid/assembly-report.txt"],
        sha256=hashlib.sha256(payload).hexdigest(),
        filenames=["assembly-report.txt"],
    )
    output = tmp_path / "reference"
    plan = AutoBuildPlan(
        "MERR-HRP-seq",
        resolve_species("human"),
        "GRCh38",
        output,
        [source],
    )
    calls = 0

    def handler(request: httpx.Request) -> httpx.Response:
        nonlocal calls
        calls += 1
        assert request.headers.get("Range") is None
        headers = {"Content-Length": str(len(payload))}
        if calls == 1:
            return httpx.Response(
                200,
                headers=headers,
                stream=_BrokenStream(payload, split),
            )
        return httpx.Response(200, headers=headers, content=payload)

    _patch_transport(monkeypatch, handler)
    monkeypatch.setattr(
        "glycornascout.autobuild.DOWNLOAD_POLICY",
        DownloadPolicy(
            max_attempts=4,
            max_no_progress_attempts=4,
            max_elapsed_seconds=30.0,
            backoff_base_seconds=0.0,
            backoff_max_seconds=0.0,
        ),
    )
    manager = AutoBuildManager(object())
    first = manager.download_plan(plan)
    assert calls == 2
    assert first["source__assembly-report"].read_bytes() == payload

    shutil.rmtree(output)
    state = json.loads(
        next((tmp_path / "download-cache").rglob("*.part.json")).read_text(encoding="utf-8")
    )
    assert state["status"] == "verified"
    assert state["etag"] is None
    assert state["verified_sha256"] == hashlib.sha256(payload).hexdigest()
    assert [row["outcome"] for row in state["attempts"]] == ["transport_error", "success"]
    assert state["attempts"][-1]["completed_offset"] == len(payload)

    cached = manager.download_plan(plan, allow_network=False)
    assert calls == 2
    assert cached["source__assembly-report"].read_bytes() == payload
    receipt = json.loads((output / "source-download.json").read_text(encoding="utf-8"))
    assert receipt["inputs"][0]["download"]["status"] == "reused-partial"
    assert receipt["inputs"][0]["download"]["attempts"][-1]["outcome"] == "success"
    assert receipt["inputs"][0]["download"]["attempts"][-1]["completed_offset"] == len(payload)


def test_finite_ranges_advance_across_repeated_interruptions(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b"abcdefghijklmnopqrst"

    class PrefixBrokenStream(httpx.SyncByteStream):
        def __init__(self, data: bytes, *, complete: bool) -> None:
            self.data = data
            self.complete = complete

        def __iter__(self):
            if self.complete:
                yield self.data
                return
            yield self.data[:3]
            raise httpx.ReadError("connection closed after three bytes")

    ranges: list[str | None] = []

    def handler(request: httpx.Request) -> httpx.Response:
        byte_range = request.headers.get("Range")
        ranges.append(byte_range)
        if byte_range is None:
            return httpx.Response(
                200,
                headers={
                    "Content-Length": str(len(payload)),
                    "ETag": '"v1"',
                },
                stream=PrefixBrokenStream(payload, complete=False),
            )
        start_text, end_text = byte_range.removeprefix("bytes=").split("-")
        start = int(start_text)
        end = int(end_text)
        assert end - start + 1 <= 8
        assert request.headers["If-Range"] == '"v1"'
        segment = payload[start : end + 1]
        return httpx.Response(
            206,
            headers={
                "Content-Range": f"bytes {start}-{end}/{len(payload)}",
                "Content-Length": str(len(segment)),
                "ETag": '"v1"',
            },
            stream=PrefixBrokenStream(segment, complete=len(segment) <= 3),
        )

    _patch_transport(monkeypatch, handler)
    monkeypatch.setattr(
        "glycornascout.autobuild.DOWNLOAD_POLICY",
        DownloadPolicy(
            max_attempts=20,
            max_no_progress_attempts=5,
            max_elapsed_seconds=30.0,
            backoff_base_seconds=0.0,
            backoff_max_seconds=0.0,
            range_chunk_bytes=8,
        ),
    )
    target = AutoBuildManager(object()).download_plan(_plan(tmp_path, payload))["source__genome"]
    assert target.read_bytes() == payload
    assert ranges == [
        None,
        "bytes=3-10",
        "bytes=6-13",
        "bytes=9-16",
        "bytes=12-19",
        "bytes=15-19",
        "bytes=18-19",
    ]
    provenance = json.loads(
        target.with_name(f"{target.name}.source.json").read_text(encoding="utf-8")
    )
    assert len(provenance["download"]["attempts"]) == 7
    assert provenance["download"]["attempts"][-1]["outcome"] == "success"


def test_206_body_overrun_is_rejected_before_checkpoint(
    tmp_path: Path,
    monkeypatch,
) -> None:
    payload = b"abcdefghijklmnopqrst"

    class OverrunStream(httpx.SyncByteStream):
        def __iter__(self):
            yield payload[3:12]

    calls = 0

    def handler(request: httpx.Request) -> httpx.Response:
        nonlocal calls
        calls += 1
        if calls == 1:
            assert request.headers.get("Range") is None
            return httpx.Response(
                200,
                headers={
                    "Content-Length": str(len(payload)),
                    "ETag": '"v1"',
                },
                stream=_BrokenStream(payload, 3),
            )
        assert request.headers.get("Range") == "bytes=3-10"
        assert request.headers.get("If-Range") == '"v1"'
        return httpx.Response(
            206,
            headers={
                "Content-Range": f"bytes 3-10/{len(payload)}",
                "ETag": '"v1"',
            },
            stream=OverrunStream(),
        )

    _patch_transport(monkeypatch, handler)
    monkeypatch.setattr(
        "glycornascout.autobuild.DOWNLOAD_POLICY",
        DownloadPolicy(
            max_attempts=4,
            max_no_progress_attempts=4,
            max_elapsed_seconds=30.0,
            backoff_base_seconds=0.0,
            backoff_max_seconds=0.0,
            range_chunk_bytes=8,
        ),
    )
    plan = _plan(tmp_path, payload)
    with pytest.raises(ReferenceError, match="exceeds declared segment length"):
        AutoBuildManager(object()).download_plan(plan)
    assert calls == 2
    assert not plan.output_dir.exists()
    cache = tmp_path / "download-cache"
    assert not list(cache.rglob("*.part"))
    state = json.loads(next(cache.rglob("*.part.json")).read_text(encoding="utf-8"))
    assert state["offset"] == 0
