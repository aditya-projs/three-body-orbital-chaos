"""Query the local SQLite FTS5 reference index for concepts with exact PDF page numbers."""

from __future__ import annotations

import argparse
import sqlite3
from pathlib import Path


DB_PATH = Path(__file__).resolve().parent.parent / "Data" / "reference_index.sqlite"


def search(query: str, category: str | None = None, limit: int = 15) -> None:
    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()
    sql = """
        SELECT d.filename, p.category, p.page_num,
               snippet(pages_fts, 4, '[', ']', '...', 24) AS snip
        FROM pages_fts p
        JOIN documents d ON d.id = p.doc_id
        WHERE pages_fts MATCH ?
    """
    params: list = [query]
    if category:
        sql += " AND p.category LIKE ?"
        params.append(f"%{category}%")
    sql += " LIMIT ?"
    params.append(limit)

    rows = cur.execute(sql, params).fetchall()
    conn.close()
    if not rows:
        print(f"No matches for {query!r}")
        return
    for fname, cat, pnum, snip in rows:
        clean_snip = " ".join(snip.split())
        print(f"[{cat}] {fname} (p.{pnum}): {clean_snip}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Search local physics PDF index.")
    parser.add_argument("query", help="FTS5 search query (e.g. 'Lyapunov', '\"figure eight\"')")
    parser.add_argument("--category", "-c", help="Filter category substring (e.g. Three_Body, Physics)")
    parser.add_argument("--limit", "-n", type=int, default=15, help="Max results")
    args = parser.parse_args()
    search(args.query, args.category, args.limit)


if __name__ == "__main__":
    main()
