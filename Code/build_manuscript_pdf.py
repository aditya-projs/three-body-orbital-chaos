"""Render full manuscript (from Notes/manuscript_v2.tex with figure embeds) into Results/manuscript.pdf."""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import mistune
import pymupdf


ROOT = Path(__file__).resolve().parent.parent
TEX_PATH = ROOT / "Notes" / "manuscript_v2.tex"
MD_EXPORT_PATH = ROOT / "Notes" / "manuscript_v2_exported.md"
OUT_PDF = ROOT / "Results" / "manuscript.pdf"
REPO_URL = "https://github.com/aditya-projs/three-body-orbital-chaos"


def _strip_braces(text: str) -> str:
    prev = None
    out = text
    while prev != out:
        prev = out
        out = re.sub(r"\{[^{}]*\}", lambda m: m.group(0)[1:-1], out)
    return out


def latex_to_markdown(tex: str, commit_sha: str) -> str:
    body_match = re.search(r"\\begin\{document\}(.*?)\\end\{document\}", tex, re.S)
    body = body_match.group(1) if body_match else tex

    title_m = re.search(r"\\title\{(.*?)\}\s*\\author\{(.*?)\}\s*\\date\{(.*?)\}", body, re.S)
    header_md = ""
    if title_m:
        title = re.sub(r"\\textbf\{(.*?)\}", r"\1", title_m.group(1)).strip()
        author_raw = title_m.group(2)
        author_parts = [p.strip() for p in author_raw.split("\\\\")]
        author_clean = []
        for p in author_parts:
            p = re.sub(r"\\small\s*", "", p)
            p = re.sub(r"\\texttt\{(.*?)\}", r"`\1`", p)
            p = p.replace("\\quad|\\quad", " | ").replace("\\&", "&")
            p = re.sub(r"\\[a-zA-Z]+\s*", " ", p)
            author_clean.append(" ".join(p.split()))
        date_str = title_m.group(3).strip()
        header_md = (
            f"# {title}\n\n"
            + "  \n".join(f"**{line}**" if i == 0 else line for i, line in enumerate(author_clean))
            + f"  \n*Date:* {date_str}\n\n---\n\n"
        )

    body = re.sub(r"\\maketitle", "", body)
    body = re.sub(
        r"\\section\*\{Code \\& Repository References\}.*?(?=\\begin\{thebibliography\})",
        "",
        body,
        flags=re.S,
    )
    body = re.sub(
        r"\\begin\{abstract\}(.*?)\\end\{abstract\}",
        lambda m: "## Abstract\n\n" + m.group(1).strip() + "\n\n",
        body,
        flags=re.S,
    )

    # Convert figures
    def _fig_repl(m: re.Match) -> str:
        block = m.group(1)
        img_m = re.search(r"\\includegraphics\[[^\]]*\]\{([^}]+)\}", block)
        cap_m = re.search(r"\\caption\{(.*?)\}", block, re.S)
        img_name = img_m.group(1) if img_m else ""
        png_name = Path(img_name).with_suffix(".png").name
        caption = cap_m.group(1).strip() if cap_m else ""
        out = ""
        if png_name:
            out += f"\n\n![](<{png_name}>)\n\n"
        if caption:
            out += f"*Figure:* {caption}\n\n"
        return out

    body = re.sub(r"\\begin\{figure\}\[[^\]]*\](.*?)\\end\{figure\}", _fig_repl, body, flags=re.S)

    # Convert tables
    table_counter = 0

    def _tab_repl(m: re.Match) -> str:
        nonlocal table_counter
        table_counter += 1
        block = m.group(1)
        cap_m = re.search(r"\\caption\{(.*?)\}", block, re.S)
        caption = cap_m.group(1).strip() if cap_m else ""
        tabular_m = re.search(r"\\begin\{tabular\}\{[^}]*\}(.*?)\\end\{tabular\}", block, re.S)
        rows_md = ""
        if tabular_m:
            raw_rows = [r.strip() for r in tabular_m.group(1).split("\\\\")]
            parsed_rows = []
            for r in raw_rows:
                r_clean = re.sub(r"\\(toprule|midrule|bottomrule|hline)\b", "", r).strip()
                if not r_clean:
                    continue
                cells = [c.strip() for c in r_clean.split("&")]
                parsed_rows.append(cells)
            if len(parsed_rows) >= 2:
                hdr = parsed_rows[0]
                sep = ["---"] * len(hdr)
                body_rows = parsed_rows[1:]
                lines = [
                    "| " + " | ".join(hdr) + " |",
                    "| " + " | ".join(sep) + " |",
                ]
                for br in body_rows:
                    if len(br) < len(hdr):
                        br = br + [""] * (len(hdr) - len(br))
                    lines.append("| " + " | ".join(br[: len(hdr)]) + " |")
                rows_md = "\n".join(lines) + "\n\n"
        return f"\n\n**Table {table_counter}.** {caption}\n\n{rows_md}"

    body = re.sub(r"\\begin\{table\}\[[^\]]*\](.*?)\\end\{table\}", _tab_repl, body, flags=re.S)

    # Equations
    body = re.sub(
        r"\\begin\{equation\}(.*?)\\end\{equation\}",
        lambda m: "\n\n$$" + m.group(1).strip() + "$$\n\n",
        body,
        flags=re.S,
    )

    # Lists
    body = re.sub(r"\\begin\{itemize\}(.*?)\\end\{itemize\}", lambda m: _itemize(m.group(1)), body, flags=re.S)
    body = re.sub(r"\\begin\{enumerate\}(.*?)\\end\{enumerate\}", lambda m: _enumerate(m.group(1)), body, flags=re.S)

    # Sections
    body = re.sub(r"\\section\*\{([^}]*)\}", r"\n\n## \1\n\n", body)
    body = re.sub(r"\\section\{([^}]*)\}", r"\n\n## \1\n\n", body)
    body = re.sub(r"\\subsection\{([^}]*)\}", r"\n\n### \1\n\n", body)

    # Inline formatting
    body = body.replace("\\&", "&").replace("\\%", "%").replace("\\_", "_")
    body = body.replace("\\'e", "é").replace("\\~n", "ñ").replace("\\v{s}", "š")
    body = body.replace("---", "—").replace("--", "–").replace("~", " ")
    body = re.sub(r"\\textbf\{([^}]*)\}", r"**\1**", body)
    body = re.sub(r"\\texttt\{([^}]*)\}", r"`\1`", body)
    body = re.sub(r"\\emph\{([^}]*)\}", r"*\1*", body)
    body = re.sub(r"\\href\{[^}]*\}\{([^}]*)\}", r"\1", body)

    # Clean math tokens inside $...$ and $$...$$ to readable Unicode/HTML
    def _clean_math(expr: str) -> str:
        s = expr.strip()
        replacements = [
            (r"\langle", "⟨"), (r"\rangle", "⟩"),
            (r"\Delta", "Δ"), (r"\varpi", "ϖ"), (r"\lambda", "λ"),
            (r"\sigma", "σ"), (r"\rho", "ρ"), (r"\tau", "τ"),
            (r"\mu", "μ"), (r"\Omega", "Ω"), (r"\omega", "ω"),
            (r"\delta", "δ"), (r"\approx", "≈"), (r"\sim", "∼"),
            (r"\le", "≤"), (r"\ge", "≥"), (r"\times", "×"),
            (r"\pm", "±"), (r"\in", "∈"), (r"\to", "→"),
            (r"\cdot", "·"), (r"\odot", "☉"), (r"\star", "★"),
            (r"\quad", "  "), (r"\qquad", "    "), (r"\,", " "), (r"\;", " "),
            (r"\textnormal", ""), (r"\mathrm", ""), (r"\mathbf", ""), (r"\mathcal", ""),
            (r"\text", ""), (r"\operatorname", ""),
            (r"\\", " "),
        ]
        for k, v in replacements:
            s = s.replace(k, v)
        s = re.sub(r"\\frac\{([^{}]+)\}\{([^{}]+)\}", r"(\1)/(\2)", s)
        s = re.sub(r"\^\{([^{}]+)\}", r"<sup>\1</sup>", s)
        s = re.sub(r"_\{([^{}]+)\}", r"<sub>\1</sub>", s)
        s = _strip_braces(s)
        return f"<i>{s}</i>"

    body = re.sub(r"\$\$(.*?)\$\$", lambda m: "\n\n<p style='text-align:center;'>" + _clean_math(m.group(1)) + "</p>\n\n", body, flags=re.S)
    body = re.sub(r"\$([^\$]+)\$", lambda m: _clean_math(m.group(1)), body)

    # Remove leftover LaTeX commands
    body = re.sub(r"\\(label|ref|cite|citet|citep|noindent|centering|small|footnotesize|setlength|resizebox|toprule|midrule|bottomrule)\b(\[[^\]]*\])?(\{[^}]*\})?", "", body)
    body = re.sub(r"\\[a-zA-Z]+", "", body)
    body = re.sub(r"\n{3,}", "\n\n", body)

    py_refs = sorted(set(re.findall(r"Code/[A-Za-z0-9_./-]+\.py", body)))
    refs_lines = [
        "## Code & Repository References",
        "",
        f"- Repository (pinned commit): [{REPO_URL}/tree/{commit_sha}]({REPO_URL}/tree/{commit_sha})",
    ]
    for ref in py_refs:
        refs_lines.append(f"- `{ref}`: [{REPO_URL}/blob/{commit_sha}/{ref}]({REPO_URL}/blob/{commit_sha}/{ref})")
    refs_md = "\n".join(refs_lines) + "\n"

    return header_md + body.strip() + "\n\n" + refs_md


def _itemize(block: str) -> str:
    items = re.findall(r"\\item\s+(.*?)(?=(?:\\item\s+)|$)", block, flags=re.S)
    return "\n" + "\n".join(f"- {it.strip()}" for it in items if it.strip()) + "\n\n"


def _enumerate(block: str) -> str:
    items = re.findall(r"\\item\s+(.*?)(?=(?:\\item\s+)|$)", block, flags=re.S)
    return "\n" + "\n".join(f"{i+1}. {it.strip()}" for i, it in enumerate(items) if it.strip()) + "\n\n"


def _build_with_tectonic(tex: str, commit_sha: str) -> bool:
    """Compile the LaTeX manuscript with Tectonic when available."""
    tectonic = shutil.which("tectonic")
    if not tectonic:
        return False

    build_tex = ROOT / "Notes" / "manuscript_v2_build.tex"
    outdir = ROOT / "Results" / ".pdf_build_tmp"
    outdir.mkdir(parents=True, exist_ok=True)
    patched = re.sub(
        r"\\newcommand\{\\repocommit\}\{[^}]*\}",
        lambda _: rf"\newcommand{{\repocommit}}{{{commit_sha}}}",
        tex,
        count=1,
    )
    build_tex.write_text(patched, encoding="utf-8")
    try:
        proc = subprocess.run(
            [tectonic, "-X", "compile", str(build_tex), "--outdir", str(outdir), "--keep-logs"],
            cwd=ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"Tectonic compilation failed:\n{proc.stdout[-4000:]}")
        built_pdf = outdir / f"{build_tex.stem}.pdf"
        OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(built_pdf, OUT_PDF)
        doc = pymupdf.open(OUT_PDF)
        print(f"Compiled {OUT_PDF} via Tectonic ({len(doc)} pages, {OUT_PDF.stat().st_size} bytes)")
        doc.close()
        return True
    finally:
        for path in (build_tex, build_tex.with_suffix(".log")):
            if path.exists():
                path.unlink()
        shutil.rmtree(outdir, ignore_errors=True)


def _current_commit() -> str:
    """Resolve the pushed HEAD commit so PDF links track the repository."""
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True, stderr=subprocess.DEVNULL
        ).strip()
    except Exception:
        return "main"


def main(commit_sha: str | None = None) -> None:
    if not commit_sha:
        commit_sha = _current_commit()
    tex = TEX_PATH.read_text(encoding="utf-8")
    md_text = latex_to_markdown(tex, commit_sha=commit_sha)
    MD_EXPORT_PATH.write_text(md_text, encoding="utf-8")

    if _build_with_tectonic(tex, commit_sha):
        return

    html_body = mistune.create_markdown(plugins=["table"], escape=False)(md_text)
    full_html = f"""<html>
<head>
<style>
  body {{ font-family: Helvetica, Arial, sans-serif; font-size: 9.2pt; line-height: 1.38; color: #1a1a1a; }}
  h1 {{ font-size: 13.5pt; color: #0b2545; border-bottom: 1.5px solid #0b2545; padding-bottom: 4px; }}
  h2 {{ font-size: 11.2pt; color: #13315c; margin-top: 12px; page-break-after: avoid; }}
  h3 {{ font-size: 9.8pt; color: #1d4e89; margin-top: 9px; page-break-after: avoid; }}
  table {{ border-collapse: collapse; width: 100%; margin: 6px 0; font-size: 7.8pt; }}
  th, td {{ border: 0.6px solid #bbbbbb; padding: 3px 4px; text-align: left; }}
  th {{ background-color: #eef3f8; font-weight: bold; }}
  img {{ display: block; max-width: 100%; max-height: 230pt; width: auto; height: auto; margin: 6px auto; }}
  code {{ font-family: Courier, monospace; font-size: 8.0pt; background-color: #f4f4f4; padding: 1px 3px; }}
  a {{ color: #0b5394; text-decoration: underline; }}
</style>
</head>
<body>{html_body}</body>
</html>"""

    # Collect PNGs from both Results/figures and Results/v2/figures into a temp archive dir
    archive_dir = ROOT / "Results" / ".pdf_figures_tmp"
    archive_dir.mkdir(parents=True, exist_ok=True)
    for src_dir in (ROOT / "Results" / "figures", ROOT / "Results" / "v2" / "figures"):
        if src_dir.exists():
            for p in src_dir.glob("*.png"):
                target = archive_dir / p.name
                target.write_bytes(p.read_bytes())

    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    mediabox = pymupdf.paper_rect("letter")
    where = mediabox + (42, 42, -42, -42)
    arch = pymupdf.Archive(str(archive_dir))
    story = pymupdf.Story(html=full_html, archive=arch)
    writer = pymupdf.DocumentWriter(str(OUT_PDF))
    more = 1
    while more:
        dev = writer.begin_page(mediabox)
        more, _ = story.place(where)
        story.draw(dev, None)
        writer.end_page()
    writer.close()

    doc = pymupdf.open(OUT_PDF)
    url_pattern = re.compile(r"https://github\.com/[^\s)\]>]+")
    added = set()
    for pno, page in enumerate(doc):
        for m in url_pattern.finditer(page.get_text("text")):
            uri = m.group(0).rstrip("),.;]")
            for r in page.search_for(uri):
                key = (pno, round(r.x0, 1), round(r.y0, 1), uri)
                if key not in added:
                    page.insert_link({"kind": pymupdf.LINK_URI, "from": r, "uri": uri})
                    added.add(key)
    tmp_pdf = OUT_PDF.with_suffix(".pdf.tmp")
    doc.save(str(tmp_pdf), garbage=4, deflate=True)
    num_pages = len(doc)
    doc.close()
    tmp_pdf.replace(OUT_PDF)

    for p in archive_dir.glob("*"):
        p.unlink()
    archive_dir.rmdir()

    print(f"Compiled {OUT_PDF} ({num_pages} pages, {OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
