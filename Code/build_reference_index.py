"""Build a searchable SQLite FTS5 reference index for all PDFs in PhysicsResearch and StudyMaterial.

Retains PDF metadata, table of contents (if present), and per-page extracted text
with 1-based PDF page numbers so every quote or concept can be cited accurately.
"""

from __future__ import annotations

import json
import sqlite3
import sys
import time
from pathlib import Path

import pymupdf


ROOT_RESEARCH = Path.home() / "Documents" / "PhysicsResearch"
ROOT_STUDY = Path.home() / "Downloads" / "StudyMaterial"
OUT_DIR = ROOT_RESEARCH / "01_Three_Body_Problem" / "Data"
DB_PATH = OUT_DIR / "reference_index.sqlite"
SUMMARY_PATH = OUT_DIR / "pdf_inventory.json"


def classify_source(path: Path) -> str:
    s = str(path)
    if str(ROOT_RESEARCH) in s:
        rel = path.relative_to(ROOT_RESEARCH)
        return f"PhysicsResearch/{rel.parts[0]}"
    if str(ROOT_STUDY) in s:
        rel = path.relative_to(ROOT_STUDY)
        return f"StudyMaterial/{rel.parts[0]}"
    return "Other"


def extract_pdf(pdf_path: Path) -> dict:
    doc = pymupdf.open(pdf_path)
    meta = doc.metadata or {}
    toc = doc.get_toc(simple=True)  # list of [level, title, page]
    pages: list[tuple[int, str]] = []
    first_pages_preview = []
    total_chars = 0
    for idx in range(len(doc)):
        page_num = idx + 1
        text = doc[idx].get_text("text") or ""
        total_chars += len(text)
        pages.append((page_num, text))
        if page_num <= 5 and text.strip():
            first_pages_preview.append(f"[p.{page_num}] " + " ".join(text.split())[:500])
    num_pages = len(doc)
    doc.close()
    return {
        "path": str(pdf_path),
        "filename": pdf_path.name,
        "category": classify_source(pdf_path),
        "size_bytes": pdf_path.stat().st_size,
        "num_pages": num_pages,
        "total_chars": total_chars,
        "metadata": meta,
        "toc": toc[:100],  # cap stored TOC preview in JSON; full TOC in DB
        "full_toc": toc,
        "preview": "\n".join(first_pages_preview)[:2500],
        "pages": pages,
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if DB_PATH.exists():
        DB_PATH.unlink()

    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()
    cur.execute(
        """
        CREATE TABLE documents (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            path TEXT UNIQUE NOT NULL,
            filename TEXT NOT NULL,
            category TEXT NOT NULL,
            size_bytes INTEGER NOT NULL,
            num_pages INTEGER NOT NULL,
            total_chars INTEGER NOT NULL,
            title TEXT,
            author TEXT,
            subject TEXT,
            toc_json TEXT
        )
        """
    )
    cur.execute(
        """
        CREATE VIRTUAL TABLE pages_fts USING fts5(
            doc_id UNINDEXED,
            path UNINDEXED,
            category UNINDEXED,
            page_num UNINDEXED,
            content,
            tokenize='unicode61'
        )
        """
    )

    pdfs = sorted(list(ROOT_RESEARCH.rglob("*.pdf")) + list(ROOT_STUDY.rglob("*.pdf")))
    inventory = []
    t0 = time.time()
    for i, pdf_path in enumerate(pdfs, 1):
        try:
            info = extract_pdf(pdf_path)
        except Exception as exc:
            print(f"ERROR reading {pdf_path}: {exc}", file=sys.stderr)
            continue

        meta = info["metadata"]
        cur.execute(
            """
            INSERT INTO documents (path, filename, category, size_bytes, num_pages, total_chars, title, author, subject, toc_json)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                info["path"],
                info["filename"],
                info["category"],
                info["size_bytes"],
                info["num_pages"],
                info["total_chars"],
                meta.get("title") or "",
                meta.get("author") or "",
                meta.get("subject") or "",
                json.dumps(info["full_toc"], ensure_ascii=False),
            ),
        )
        doc_id = cur.lastrowid
        cur.executemany(
            "INSERT INTO pages_fts (doc_id, path, category, page_num, content) VALUES (?, ?, ?, ?, ?)",
            [(doc_id, info["path"], info["category"], pnum, ptxt) for pnum, ptxt in info["pages"]],
        )
        inventory.append(
            {
                "id": doc_id,
                "path": info["path"],
                "filename": info["filename"],
                "category": info["category"],
                "num_pages": info["num_pages"],
                "total_chars": info["total_chars"],
                "title": meta.get("title") or "",
                "author": meta.get("author") or "",
                "toc_count": len(info["full_toc"]),
                "toc_sample": info["toc"][:25],
                "preview": info["preview"],
            }
        )
        if i % 20 == 0 or i == len(pdfs):
            print(f"Indexed {i}/{len(pdfs)} PDFs ({time.time() - t0:.1f}s)")

    conn.commit()
    conn.close()

    SUMMARY_PATH.write_text(json.dumps(inventory, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Done. Indexed {len(inventory)} PDFs into {DB_PATH}")


if __name__ == "__main__":
    main()
