"""Render Notes/manuscript.md with embedded figures into Results/manuscript.pdf cleanly."""

from __future__ import annotations

import re
from pathlib import Path

import mistune
import pymupdf


ROOT = Path(__file__).resolve().parent.parent
MD_PATH = ROOT / "Notes" / "manuscript.md"
OUT_PDF = ROOT / "Results" / "manuscript.pdf"


def latex_inline_to_html(expr: str) -> str:
    # Handle common LaTeX constructs into clean HTML
    s = expr.strip()
    token_map = [
        (r"\langle", "&lang;"),
        (r"\rangle", "&rang;"),
        (r"\Delta", "&Delta;"),
        (r"\varpi", "&varpi;"),
        (r"\lambda", "&lambda;"),
        (r"\sigma", "&sigma;"),
        (r"\rho", "&rho;"),
        (r"\tau", "&tau;"),
        (r"\mu", "&mu;"),
        (r"\Omega", "&Omega;"),
        (r"\omega", "&omega;"),
        (r"\delta", "&delta;"),
        (r"\approx", "&approx;"),
        (r"\sim", "&sim;"),
        (r"\le", "&le;"),
        (r"\ge", "&ge;"),
        (r"\times", "&times;"),
        (r"\pm", "&plusmn;"),
        (r"\in", "&isin;"),
        (r"\to", "&rarr;"),
        (r"\cdot", "&middot;"),
        (r"\min", "min"),
        (r"\%", "%"),
        (r"\{", "{"),
        (r"\}", "}"),
        (r"^\circ", "&deg;"),
        (r"\circ", "&deg;"),
        (r"\dot{y}", "y&#775;"),
        (r"\dot{x}", "x&#775;"),
        (r"\ddot{I}", "I&#776;"),
        (r"\odot", "&#9737;"),
        (r"\star", "&starf;"),
        (r"\sin", "sin"),
        (r"\ln", "ln"),
        (r"\sum_k", "&sum;<sub>k</sub>"),
        (r"\|", "||"),
        (r"\;", " "),
        (r"\,", " "),
        (r"\ ", " "),
    ]
    for k, v in token_map:
        s = s.replace(k, v)
    s = re.sub(r"\\mathcal\{([^\}]+)\}", r"\1", s)
    s = re.sub(r"\\text\{([^\}]+)\}", r"\1", s)
    s = re.sub(r"\\mathbf\{([^\}]+)\}", r"<b>\1</b>", s)
    s = re.sub(r"\\frac\{([^\}]+)\}\{([^\}]+)\}", r"(\1)/(\2)", s)
    # Superscripts and subscripts
    s = re.sub(r"\^\{([^\}]+)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"\^([A-Za-z0-9\-\+]+)", r"<sup>\1</sup>", s)
    s = re.sub(r"_\{([^\}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"_([A-Za-z0-9]+)", r"<sub>\1</sub>", s)
    return f"<i>{s}</i>"


def main() -> None:
    raw = MD_PATH.read_text(encoding="utf-8")
    # Replace display equations before markdown parsing
    raw = raw.replace(
        r"$$\ddot{\mathbf{r}}_i = -G \sum_{\substack{j=1 \\ j \neq i}}^{3} m_j \frac{\mathbf{r}_i - \mathbf{r}_j}{r_{ij}^3}, \qquad i \in \{1, 2, 3\}. \tag{1}$$",
        "\n<p style='text-align:center; font-size:10.5pt; margin:8px 0;'><i><b>r&#776;</b><sub>i</sub> = &minus;G &sum;<sub>j&ne;i</sub> m<sub>j</sub> (<b>r</b><sub>i</sub> &minus; <b>r</b><sub>j</sub>) / r<sub>ij</sub><sup>3</sup>, &nbsp;&nbsp; i &isin; {1, 2, 3} &nbsp;&nbsp;&nbsp; (1)</i></p>\n",
    )
    raw = raw.replace("../Results/figures/", "")

    # Protect inline $...$ as placeholders before mistune so mistune doesn't eat underscores inside math
    math_slots: list[str] = []

    def _stash(m: re.Match) -> str:
        idx = len(math_slots)
        math_slots.append(latex_inline_to_html(m.group(1)))
        return f"@@MATH{idx}@@"

    stashed = re.sub(r"\$([^\$]+)\$", _stash, raw)
    html_body = mistune.create_markdown(plugins=["table"], escape=False)(stashed)
    for idx, html_expr in enumerate(math_slots):
        html_body = html_body.replace(f"@@MATH{idx}@@", html_expr)

    full_html = f"""
    <html>
    <head>
    <style>
      body {{ font-family: Helvetica, Arial, sans-serif; font-size: 9.5pt; line-height: 1.42; color: #1a1a1a; }}
      h1 {{ font-size: 14.5pt; color: #0b2545; border-bottom: 1.5px solid #0b2545; padding-bottom: 4px; }}
      h2 {{ font-size: 11.5pt; color: #13315c; margin-top: 14px; }}
      h3 {{ font-size: 10pt; color: #1d4e89; margin-top: 10px; }}
      table {{ border-collapse: collapse; width: 100%; margin: 8px 0; font-size: 8.2pt; }}
      th, td {{ border: 0.6px solid #bbbbbb; padding: 4px 5px; text-align: left; }}
      th {{ background-color: #eef3f8; font-weight: bold; }}
      img {{ max-width: 100%; height: auto; margin: 6px 0; }}
      code {{ font-family: Courier, monospace; font-size: 8.3pt; background-color: #f4f4f4; padding: 1px 3px; }}
    </style>
    </head>
    <body>{html_body}</body>
    </html>
    """
    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    mediabox = pymupdf.paper_rect("letter")
    where = mediabox + (42, 42, -42, -42)
    arch = pymupdf.Archive(str(ROOT / "Results" / "figures"))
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
    doc.rewrite_images(dpi_threshold=200, dpi_target=150, quality=85)
    tmp_pdf = OUT_PDF.with_suffix(".pdf.tmp")
    doc.save(str(tmp_pdf), garbage=4, deflate=True)
    num_pages = len(doc)
    doc.close()
    tmp_pdf.replace(OUT_PDF)
    print(f"Compiled {OUT_PDF} ({num_pages} pages, {OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
