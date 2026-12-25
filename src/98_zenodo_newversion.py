# SPDX-License-Identifier: Apache-2.0
"""Create and publish a new Zenodo version of this record.

    python src/98_zenodo_newversion.py draft
    python src/98_zenodo_newversion.py publish

The token is read from ZENODO_TOKEN and is passed to curl through stdin config, never printed
and never in argv. HTTP goes through curl (CURL env var or PATH).
"""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time
import uuid

ROOT = pathlib.Path(__file__).resolve().parent.parent
NAME = "minform"
RECORD_ID = "25011913"
CONCEPT_DOI = "10.5281/zenodo.25011912"
NEW_VERSION = "0.1.1"
TAG = "v0.1.1"
REPO_URL = "https://github.com/beici-dev/minform"
TITLE = "minform: mineral formula recalculation with the basis made explicit"
DESCRIPTION = (
    "Mineral formula recalculation from electron microprobe analyses. An electron microprobe returns "
    "oxide weight percentages; turning them into a mineral formula requires three decisions that "
    "published tables often leave implicit, the normalisation basis, the estimate of ferric iron, and the "
    "site assignment. This library makes all three explicit and reports the electrostatic imbalance of "
    "every formula it produces. Includes feldspar, pyroxene, olivine, garnet and amphibole calculations, "
    "the last on both the 23-oxygen basis and the IMA recommended 13-cation basis, which disagree by more "
    "than 0.1 atoms of ferric iron on an ordinary hornblende. Validated by round trip from ideal "
    "compositions, so the tests are independent of any published table. Version 0.1.1 restores the full "
    "MIT licence text and copyright notice and brings the README example and notebook outputs to the "
    "current repository state."
)
ZIP_NAME = "minform.zip"
ZIP_PATH = pathlib.Path(os.environ.get("OP1_ZIP_PATH", ROOT / "dist" / "minform-0.1.1.zip"))
EXTRA_FILES = []
STATE = pathlib.Path(os.environ.get("OP1_ZENODO_STATE",
    pathlib.Path(tempfile.gettempdir()) / "zenodo_state_minform_011.json"))
API = "https://zenodo.org/api"
TODAY = "2026-12-15"
LICENSE_ID = "mit-license"
CURL = os.environ.get("CURL") or shutil.which("curl") or "curl"
PROXY = os.environ.get("ZENODO_PROXY", "")


class Resp:
    def __init__(self, status: int, text: str):
        self.status_code = status
        self.text = text

    def json(self) -> dict:
        return json.loads(self.text) if self.text.strip() else {}


def token() -> str:
    tok = os.environ.get("ZENODO_TOKEN", "")
    if not tok:
        sys.exit("ZENODO_TOKEN is not set")
    return tok


def _once(method: str, url: str, timeout: int, *, body=None, upload=None, proxy: bool) -> Resp:
    cfg = f'header = "Authorization: Bearer {token()}"\n'
    args = [CURL, "-sS", "--max-time", str(timeout), "-K", "-", "-w", "\n%{http_code}",
            "-X", method, url]
    if proxy and PROXY:
        args[1:1] = ["--proxy", PROXY]
    tmp = None
    try:
        if body is not None:
            tmp = pathlib.Path(tempfile.gettempdir()) / f"zen_{uuid.uuid4().hex}.json"
            tmp.write_text(json.dumps(body), encoding="utf-8")
            args += ["-H", "Content-Type: application/json", "--data-binary", f"@{tmp}"]
        if upload is not None:
            name, path = upload
            args += ["--form", f"name={name}", "--form", f"file=@{path}"]
        proc = subprocess.run(args, input=cfg, capture_output=True, text=True,
                              encoding="utf-8", errors="replace", timeout=timeout + 30)
    finally:
        if tmp is not None:
            try:
                tmp.unlink()
            except OSError:
                pass
    out = proc.stdout or ""
    body_text, sep, code = out.rpartition("\n")
    try:
        status = int(code) if sep else 0
    except ValueError:
        status = 0
    if proc.returncode != 0 or not (200 <= status < 300):
        body_text = body_text or proc.stderr.strip()
        status = status or 0
    return Resp(status, body_text)


def req(method: str, url: str, timeout: int = 60, **kw) -> Resp:
    """Retry transport failures; return the first HTTP response, 2xx or not."""
    last = Resp(0, "no attempt")
    for attempt in range(8):
        try:
            r = _once(method, url, timeout, proxy=bool(PROXY) and attempt % 2 == 0, **kw)
        except subprocess.TimeoutExpired as exc:
            r = Resp(0, f"timeout {exc}")
        except Exception as exc:  # noqa: BLE001
            r = Resp(0, f"{type(exc).__name__}: {exc}")
        if r.status_code >= 200:
            return r
        last = r
        time.sleep(3 + attempt * 2)
    return last


def check(r: Resp, what: str) -> dict:
    if not (200 <= r.status_code < 300):
        print(f"ERROR {what}: HTTP {r.status_code}")
        print(r.text[:800])
        sys.exit(1)
    try:
        return r.json()
    except ValueError:
        return {}


def load_state() -> dict:
    if not STATE.exists():
        sys.exit(f"no state file {STATE}; run draft first")
    return json.loads(STATE.read_text(encoding="utf-8"))


def draft() -> None:
    r = req("POST", f"{API}/deposit/depositions/{RECORD_ID}/actions/newversion", 60)
    j = check(r, "newversion")
    links = j.get("links", {})
    url = links.get("new_draft") or links.get("latest_draft") or links.get("self")
    if not url:
        print("no new_draft link in response keys:", list(links))
        sys.exit(1)
    draft_id = url.rstrip("/").split("/")[-1]
    d = check(req("GET", f"{API}/deposit/depositions/{draft_id}", 60), "get draft")
    md = d.get("metadata", {})
    pr = md.get("prereserve_doi") or {}
    doi = pr.get("doi") if isinstance(pr, dict) else None
    state = {"draft_id": str(draft_id), "reserved_doi": doi, "record_id": RECORD_ID,
             "version": NEW_VERSION, "tag": TAG}
    STATE.write_text(json.dumps(state, indent=2), encoding="utf-8")
    print(json.dumps(state, indent=2))
    print("draft metadata keys:", sorted(md.keys()))
    print("draft files:", [(f.get("id"), f.get("filename")) for f in d.get("files", [])])


def publish() -> None:
    state = load_state()
    draft_id = state["draft_id"]
    base = f"{API}/deposit/depositions/{draft_id}"

    d = check(req("GET", base, 60), "get draft")
    md = d.get("metadata", {})
    keep = ["creators", "keywords", "license", "access_right", "upload_type", "publication_type",
            "language", "notes", "communities", "contributors", "subjects"]
    meta = {k: md[k] for k in keep if k in md and md[k] not in (None, [], "")}
    meta.update({
        "title": TITLE,
        "description": DESCRIPTION,
        "license": LICENSE_ID,
        "version": NEW_VERSION,
        "publication_date": TODAY,
        "related_identifiers": [{
            "identifier": f"{REPO_URL}/tree/{TAG}",
            "relation": "isSupplementTo",
            "scheme": "url",
            "resource_type": "software",
        }],
    })
    meta.setdefault("upload_type", "software")

    check(req("PUT", base, 60, body={"metadata": meta}), "update metadata")

    files = check(req("GET", f"{base}/files", 60), "list files")
    for f in files:
        fid = f.get("id")
        check(req("DELETE", f"{base}/files/{fid}", 60), f"delete file {fid}")

    uploads = [(ZIP_NAME, ZIP_PATH)] + EXTRA_FILES
    report_files = []
    for name, path in uploads:
        if not path.exists():
            sys.exit(f"missing upload {path}")
        data = path.read_bytes()
        r = req("POST", f"{base}/files", 900, upload=(name, path))
        check(r, f"upload {name}")
        report_files.append({
            "name": name, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()
        })
        print(f"uploaded {name}: {len(data)} bytes sha256 {report_files[-1]['sha256']}")

    pub = check(req("POST", f"{base}/actions/publish", 180), "publish")
    record_id = str(pub.get("record_id") or pub.get("id") or draft_id)
    rec = check(req("GET", f"{API}/records/{record_id}", 60), "get published record")
    doi = rec.get("doi") or state.get("reserved_doi")
    state.update({"published": True, "record_id": record_id, "doi": doi,
                  "files": report_files, "url": f"https://zenodo.org/records/{record_id}"})
    STATE.write_text(json.dumps(state, indent=2), encoding="utf-8")
    print(json.dumps(state, indent=2))


if __name__ == "__main__":
    import traceback
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    try:
        if mode == "draft":
            draft()
        elif mode == "publish":
            publish()
        else:
            sys.exit("usage: 98_zenodo_newversion.py draft|publish")
    except SystemExit:
        raise
    except Exception:  # noqa: BLE001
        traceback.print_exc(file=sys.stdout)
        sys.exit(1)
