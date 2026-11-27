# /// script
# requires-python = ">=3.10"
# dependencies = ["requests"]
# ///
"""Sync literature PDFs from the shared volume and convert them to Markdown with GROBID.

1. Copies PDFs in the shared folder that are not yet in lit/pdfs/.
2. Converts every PDF in lit/pdfs/ that has no lit/text/<name>.md yet:
   the PDF goes to a local GROBID server, the TEI XML is saved to lit/text/tei/,
   and a Markdown version is written to lit/text/.

If GROBID is not already running, the script starts it ($GROBID_HOME, default
~/tools/grobid) and stops it when finished.

Usage:
    uv run lit/sync_lit.py            # normal run
    uv run lit/sync_lit.py --force    # reconvert everything
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import signal
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests

DEFAULT_SOURCE = Path("/Volumes/kwongroup/Hayden Bhavsar/pdf_share/cartilage")
LIT_DIR = Path(__file__).resolve().parent
PDF_DIR = LIT_DIR / "pdfs"
TEXT_DIR = LIT_DIR / "text"
TEI_DIR = TEXT_DIR / "tei"

GROBID_HOME = Path(os.environ.get("GROBID_HOME", Path.home() / "tools" / "grobid"))
JAVA_HOME_21 = Path("/opt/homebrew/opt/openjdk@21/libexec/openjdk.jdk/Contents/Home")
STARTUP_TIMEOUT_S = 300
REQUEST_TIMEOUT_S = 600

NS = {"tei": "http://www.tei-c.org/ns/1.0"}


# --------------------------------------------------------------------------- sync
def copy_new_pdfs(source: Path) -> list[Path]:
    PDF_DIR.mkdir(parents=True, exist_ok=True)
    existing = {p.name for p in PDF_DIR.glob("*.pdf")}
    copied = []
    for src in sorted(source.iterdir()):
        if src.suffix.lower() != ".pdf" or src.name.startswith("._"):
            continue
        if src.name in existing:
            continue
        dest = PDF_DIR / src.name
        shutil.copy2(src, dest)
        copied.append(dest)
        print(f"  copied: {src.name}")
    return copied


def pdfs_needing_conversion(force: bool) -> list[Path]:
    pdfs = sorted(p for p in PDF_DIR.glob("*") if p.suffix.lower() == ".pdf")
    if force:
        return pdfs
    return [p for p in pdfs if not (TEXT_DIR / f"{p.stem}.md").exists()]


# --------------------------------------------------------------------------- grobid server
def grobid_alive(url: str) -> bool:
    try:
        r = requests.get(f"{url}/api/isalive", timeout=3)
        return r.ok and r.text.strip().lower() == "true"
    except requests.RequestException:
        return False


def start_grobid(url: str) -> subprocess.Popen:
    gradlew = GROBID_HOME / "gradlew"
    if not gradlew.exists():
        sys.exit(f"GROBID not found at {GROBID_HOME} (set GROBID_HOME).")
    env = os.environ.copy()
    if JAVA_HOME_21.exists():
        env["JAVA_HOME"] = str(JAVA_HOME_21)
    log_path = LIT_DIR / "text" / "grobid_server.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log = open(log_path, "w")
    print(f"Starting GROBID from {GROBID_HOME} (log: {log_path}) ...")
    proc = subprocess.Popen(
        [str(gradlew), "run", "--no-daemon"],
        cwd=GROBID_HOME,
        env=env,
        stdout=log,
        stderr=subprocess.STDOUT,
        start_new_session=True,  # own process group so we can stop gradle + java together
    )
    deadline = time.time() + STARTUP_TIMEOUT_S
    while time.time() < deadline:
        if proc.poll() is not None:
            sys.exit(f"GROBID exited during startup; see {log_path}")
        if grobid_alive(url):
            print("GROBID is up.")
            return proc
        time.sleep(3)
    stop_grobid(proc)
    sys.exit(f"GROBID did not start within {STARTUP_TIMEOUT_S}s; see {log_path}")


def stop_grobid(proc: subprocess.Popen) -> None:
    if proc.poll() is not None:
        return
    print("Stopping GROBID ...")
    try:
        os.killpg(proc.pid, signal.SIGTERM)
        proc.wait(timeout=30)
    except (ProcessLookupError, subprocess.TimeoutExpired):
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


def process_pdf(url: str, pdf: Path) -> str:
    with open(pdf, "rb") as fh:
        r = requests.post(
            f"{url}/api/processFulltextDocument",
            files={"input": (pdf.name, fh, "application/pdf")},
            data={
                "consolidateHeader": "1",
                "includeRawCitations": "1",
                "segmentSentences": "0",
            },
            timeout=REQUEST_TIMEOUT_S,
        )
    r.raise_for_status()
    return r.text


# --------------------------------------------------------------------------- TEI -> Markdown
def text_of(el: ET.Element | None) -> str:
    if el is None:
        return ""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def person_name(pers: ET.Element) -> str:
    parts = [text_of(f) for f in pers.findall("tei:forename", NS)]
    parts.append(text_of(pers.find("tei:surname", NS)))
    return " ".join(p for p in parts if p)


def render_div(div: ET.Element, lines: list[str]) -> None:
    head = div.find("tei:head", NS)
    if head is not None and text_of(head):
        n = head.get("n")
        title = f"{n} {text_of(head)}" if n else text_of(head)
        lines += [f"## {title}", ""]
    for child in div:
        tag = child.tag.split("}")[-1]
        if tag == "p":
            lines += [text_of(child), ""]
        elif tag == "formula":
            lines += [f"`{text_of(child)}`", ""]
        elif tag == "list":
            lines += [f"- {text_of(item)}" for item in child.findall("tei:item", NS)] + [""]
        elif tag == "div":
            render_div(child, lines)


def tei_to_markdown(tei: str) -> str:
    root = ET.fromstring(tei)
    header = root.find("tei:teiHeader", NS)
    lines: list[str] = []

    title = text_of(header.find(".//tei:titleStmt/tei:title", NS)) if header is not None else ""
    lines += [f"# {title or 'Untitled'}", ""]

    if header is not None:
        analytic = header.find(".//tei:sourceDesc//tei:analytic", NS)
        if analytic is not None:
            authors = [
                person_name(p)
                for p in analytic.findall("tei:author/tei:persName", NS)
            ]
            authors = [a for a in authors if a]
            if authors:
                lines.append(f"**Authors:** {', '.join(authors)}  ")
        monogr = header.find(".//tei:sourceDesc//tei:monogr", NS)
        if monogr is not None:
            journal = text_of(monogr.find("tei:title", NS))
            date = monogr.find("tei:imprint/tei:date", NS)
            year = (date.get("when") or text_of(date))[:4] if date is not None else ""
            meta = ", ".join(x for x in (journal, year) if x)
            if meta:
                lines.append(f"**Source:** {meta}  ")
        doi = text_of(header.find(".//tei:sourceDesc//tei:idno[@type='DOI']", NS))
        if doi:
            lines.append(f"**DOI:** {doi}  ")
        lines.append("")

        abstract = header.find(".//tei:profileDesc/tei:abstract", NS)
        if abstract is not None and text_of(abstract):
            lines += ["## Abstract", ""]
            paras = abstract.findall(".//tei:p", NS)
            if paras:
                for p in paras:
                    lines += [text_of(p), ""]
            else:
                lines += [text_of(abstract), ""]

    body = root.find("tei:text/tei:body", NS)
    if body is not None:
        for div in body.findall("tei:div", NS):
            render_div(div, lines)

        figures = body.findall(".//tei:figure", NS)
        if figures:
            lines += ["## Figures and tables", ""]
            for fig in figures:
                label = text_of(fig.find("tei:head", NS)) or text_of(fig.find("tei:label", NS))
                desc = text_of(fig.find("tei:figDesc", NS))
                if label or desc:
                    lines += [f"- **{label or 'Figure'}**: {desc}", ""]

    back = root.find("tei:text/tei:back", NS)
    if back is not None:
        for div in back.findall("tei:div", NS):
            if div.get("type") in ("acknowledgement", "annex", "availability", "funding"):
                render_div(div, lines)
        bibl = back.findall(".//tei:listBibl/tei:biblStruct", NS)
        if bibl:
            lines += ["## References", ""]
            for i, b in enumerate(bibl, 1):
                raw = b.find("tei:note[@type='raw_reference']", NS)
                ref = text_of(raw) if raw is not None else text_of(b)
                lines.append(f"{i}. {ref}")
            lines.append("")

    return "\n".join(lines).rstrip() + "\n"


# --------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", type=Path, default=DEFAULT_SOURCE, help="shared folder with PDFs")
    ap.add_argument("--force", action="store_true", help="reconvert all PDFs in lit/pdfs")
    ap.add_argument("--grobid-url", default="http://localhost:8070")
    args = ap.parse_args()

    if not args.source.is_dir():
        print(f"Source folder not found: {args.source}\nIs the shared volume mounted?", file=sys.stderr)
        return 1

    print(f"Checking {args.source} ...")
    copied = copy_new_pdfs(args.source)
    todo = pdfs_needing_conversion(args.force)
    print(f"{len(copied)} new PDF(s) copied; {len(todo)} PDF(s) to convert.")
    if not todo:
        return 0

    TEI_DIR.mkdir(parents=True, exist_ok=True)
    proc = None if grobid_alive(args.grobid_url) else start_grobid(args.grobid_url)
    converted, failed = [], []
    try:
        for pdf in todo:
            print(f"  converting: {pdf.name}")
            try:
                tei = process_pdf(args.grobid_url, pdf)
                (TEI_DIR / f"{pdf.stem}.tei.xml").write_text(tei, encoding="utf-8")
                (TEXT_DIR / f"{pdf.stem}.md").write_text(tei_to_markdown(tei), encoding="utf-8")
                converted.append(pdf)
            except Exception as e:  # keep going on per-file failures
                print(f"    FAILED: {e}", file=sys.stderr)
                failed.append(pdf)
    finally:
        if proc is not None:
            stop_grobid(proc)

    print(f"\nDone: copied {len(copied)}, converted {len(converted)}, failed {len(failed)}.")
    for f in failed:
        print(f"  failed: {f.name}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
