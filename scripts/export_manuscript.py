#!/usr/bin/env python3
"""Export bioRxiv Markdown manuscript with embedded figures to PDF (headless Chrome/Chromium) and DOCX (macOS textutil).

Defaults to the newest ``manuscript/FBR_Meta_Analysis_bioRxiv_Draft<N>.md``; outputs are written next to it."""

from __future__ import annotations

import argparse
import base64
import html
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

CHROME_NAMES = ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome")
MACOS_CHROME = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
DRAFT_GLOB = "FBR_Meta_Analysis_bioRxiv_Draft*.md"


def find_chrome(explicit: str | None = None) -> str:
    """``--chrome`` if given, else the first Chrome/Chromium on PATH, else the macOS app bundle."""
    if explicit:
        if Path(explicit).is_file() or shutil.which(explicit):
            return shutil.which(explicit) or explicit
        raise FileNotFoundError(f"--chrome {explicit!r} is not an executable file or a command on PATH")
    for name in CHROME_NAMES:
        found = shutil.which(name)
        if found:
            return found
    if MACOS_CHROME.is_file():
        return str(MACOS_CHROME)
    raise FileNotFoundError(
        "No Chrome/Chromium found (looked for " + ", ".join(CHROME_NAMES) + f" on PATH and {MACOS_CHROME}); "
        "install one or pass --chrome /path/to/chrome"
    )


def newest_draft(manuscript_dir: Path) -> Path:
    """The draft with the highest number (Draft10 sorts after Draft9)."""
    drafts = [p for p in manuscript_dir.glob(DRAFT_GLOB) if re.search(r"Draft(\d+)\.md$", p.name)]
    if not drafts:
        raise FileNotFoundError(f"No {DRAFT_GLOB} in {manuscript_dir}; pass --input")
    return max(drafts, key=lambda p: int(re.search(r"Draft(\d+)\.md$", p.name).group(1)))

FIGURE_FILES = {
    "Figure 1.": "figure1_material_programs.png",
    "Figure 2.": "figure2_severity_axis.png",
    "Figure 3.": "figure3_fibroblast_persistence.png",
    "Supplementary Figure S1.": "figure_s1_library_discordance.png",
}

CSS = """
@page { size: letter; margin: 0.85in 0.85in 0.9in 0.85in; }
body {
  font-family: "Georgia", "Times New Roman", serif;
  font-size: 10.5pt;
  line-height: 1.45;
  color: #1a1a1a;
  max-width: 7.0in;
  margin: 0 auto;
}
h1 {
  font-family: "Helvetica Neue", Arial, sans-serif; font-size: 16pt;
  line-height: 1.25; margin: 0 0 10pt 0; color: #111;
}
h2 {
  font-family: "Helvetica Neue", Arial, sans-serif; font-size: 12.5pt;
  margin: 16pt 0 6pt 0; border-bottom: 0.75pt solid #ccc;
  padding-bottom: 2pt; page-break-after: avoid;
}
h3 {
  font-family: "Helvetica Neue", Arial, sans-serif; font-size: 10.8pt;
  margin: 12pt 0 4pt 0; page-break-after: avoid;
}
p { margin: 0 0 8pt 0; text-align: justify; }
p.meta { text-align: left; margin-bottom: 4pt; }
hr { border: none; border-top: 0.6pt solid #bbb; margin: 12pt 0; }
code {
  font-family: "Menlo", "Courier New", monospace; font-size: 8.8pt;
  background: #f4f4f4; padding: 0.5pt 3pt; border-radius: 2pt;
}
ul, ol { margin: 4pt 0 8pt 18pt; padding: 0; }
li { margin-bottom: 3.5pt; text-align: justify; }
table {
  width: 100%; border-collapse: collapse; margin: 10pt 0 12pt 0;
  font-size: 8.5pt; line-height: 1.3; page-break-inside: avoid;
}
th, td { border: 0.5pt solid #bbb; padding: 4pt 5pt; vertical-align: top; text-align: left; }
th { background: #f2f4f7; font-family: "Helvetica Neue", Arial, sans-serif; font-weight: 600; }
.figure-block { page-break-before: always; break-inside: avoid; margin: 8pt 0 14pt 0; }
.figure-block img {
  display: block; max-width: 100%; max-height: 6.4in;
  width: auto; height: auto; margin: 0 auto 10pt auto;
}
.figure-caption { font-size: 9.5pt; line-height: 1.4; text-align: justify; }
"""


def _render_math(expr: str) -> str:
    s = expr.strip()
    s = s.replace("{,}", ",")
    s = s.replace(r"\%", "%")
    s = re.sub(r"\\text\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\log_2", "log<sub>2</sub>", s)
    s = re.sub(r"\\log", "log", s)
    s = re.sub(r"\\rho", "&rho;", s)
    s = re.sub(r"\\alpha", "&alpha;", s)
    s = re.sub(r"\\beta", "&beta;", s)
    s = re.sub(r"\\gamma", "&gamma;", s)
    s = re.sub(r"\\kappa", "&kappa;", s)
    s = re.sub(r"\\mu", "&mu;", s)
    s = re.sub(r"\\ge\b", "&ge;", s)
    s = re.sub(r"\\le\b", "&le;", s)
    s = re.sub(r"\\times\b", "&times;", s)
    s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"\^([A-Za-z0-9+\-])", r"<sup>\1</sup>", s)
    s = re.sub(r"_([A-Za-z0-9])", r"<sub>\1</sub>", s)
    return s


def _inline(text: str) -> str:
    tokens: list[str] = []

    def stash(val: str) -> str:
        idx = len(tokens)
        tokens.append(val)
        return f"\x00{idx}\x00"

    text = text.replace(r"\*", stash("*"))
    text = re.sub(r"`([^`]+)`", lambda m: stash(f"<code>{html.escape(m.group(1))}</code>"), text)
    text = re.sub(r"\$([^$]+)\$", lambda m: stash(_render_math(m.group(1))), text)
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", text)
    text = re.sub(r"\x00(\d+)\x00", lambda m: tokens[int(m.group(1))], text)
    return text


def _img_tag(fig_dir: Path, filename: str, embed_base64: bool) -> str:
    path = fig_dir / filename
    if embed_base64:
        b64 = base64.b64encode(path.read_bytes()).decode("ascii")
        src = f"data:image/png;base64,{b64}"
    else:
        src = path.resolve().as_uri()
    return f'<img src="{src}" alt="{html.escape(filename)}">'


def markdown_to_html(md_text: str, fig_dir: Path, embed_base64: bool = True) -> str:
    lines = md_text.splitlines()
    out: list[str] = []
    i = 0
    in_figures = False
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        if not stripped:
            i += 1
            continue
        if stripped == "---":
            out.append("<hr>")
            i += 1
            continue
        if stripped.startswith("# "):
            out.append(f"<h1>{_inline(stripped[2:])}</h1>")
            i += 1
            continue
        if stripped.startswith("## "):
            heading = stripped[3:]
            in_figures = heading.strip() == "Figure Legends"
            out.append(f"<h2>{_inline(heading)}</h2>")
            i += 1
            continue
        if stripped.startswith("### "):
            out.append(f"<h3>{_inline(stripped[4:])}</h3>")
            i += 1
            continue
        if stripped.startswith("|") and i + 1 < len(lines) and set(lines[i + 1].strip()) <= set("|-: "):
            headers = [c.strip() for c in stripped.strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            ths = "".join(f"<th>{_inline(h)}</th>" for h in headers)
            body = "".join(
                "<tr>" + "".join(f"<td>{_inline(c)}</td>" for c in r) + "</tr>" for r in rows
            )
            out.append(f"<table><thead><tr>{ths}</tr></thead><tbody>{body}</tbody></table>")
            continue
        if stripped.startswith("- "):
            items = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                items.append(f"<li>{_inline(lines[i].strip()[2:])}</li>")
                i += 1
            out.append("<ul>" + "".join(items) + "</ul>")
            continue
        if re.match(r"^\d+\.\s+", stripped):
            items = []
            while i < len(lines) and re.match(r"^\d+\.\s+", lines[i].strip()):
                item_text = re.sub(r"^\d+\.\s+", "", lines[i].strip())
                items.append(f"<li>{_inline(item_text)}</li>")
                i += 1
            out.append("<ol>" + "".join(items) + "</ol>")
            continue
        para_lines = [line]
        i += 1
        while (
            i < len(lines)
            and lines[i].strip()
            and not lines[i].strip().startswith(("#", "---", "|", "- "))
            and not re.match(r"^\d+\.\s+", lines[i].strip())
        ):
            para_lines.append(lines[i])
            i += 1
        matched_fig = None
        if in_figures:
            for prefix, fname in FIGURE_FILES.items():
                if para_lines[0].strip().startswith(f"**{prefix}"):
                    matched_fig = fname
                    break
        joined = (
            "<br>\n".join(_inline(p.rstrip()) for p in para_lines)
            if len(para_lines) > 1 and para_lines[0].endswith("  ")
            else _inline(" ".join(p.strip() for p in para_lines))
        )
        if matched_fig:
            out.append(
                f'<div class="figure-block">{_img_tag(fig_dir, matched_fig, embed_base64)}'
                f'<p class="figure-caption">{joined}</p></div>'
            )
        else:
            cls = ' class="meta"' if i < 12 else ""
            out.append(f"<p{cls}>{joined}</p>")

    body_html = "\n".join(out)
    if "$" in body_html:
        raise ValueError("Unconverted LaTeX math '$' remains in HTML output")
    return (
        f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{CSS}</style></head>"
        f"<body>{body_html}</body></html>"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, default=None, help=f"Default: newest manuscript/{DRAFT_GLOB}")
    ap.add_argument("--figures", type=Path, default=Path("results_v3/figures"))
    ap.add_argument("--out-pdf", type=Path, default=None, help="Default: the input path with .pdf")
    ap.add_argument("--out-docx", type=Path, default=None, help="Default: the input path with .docx")
    ap.add_argument("--no-docx", action="store_true", help="Skip the DOCX (needs macOS textutil)")
    ap.add_argument("--chrome", default=None, help="Chrome/Chromium executable (default: search PATH)")
    args = ap.parse_args()

    if args.input is None:
        args.input = newest_draft(Path("manuscript"))
    args.out_pdf = args.out_pdf or args.input.with_suffix(".pdf")
    args.out_docx = args.out_docx or args.input.with_suffix(".docx")
    chrome = find_chrome(args.chrome)
    if not args.no_docx and shutil.which("textutil") is None:
        raise RuntimeError(
            f"DOCX export uses textutil, which is macOS-only (platform: {sys.platform}); rerun with --no-docx"
        )

    md_text = args.input.read_text(encoding="utf-8")
    html_text = markdown_to_html(md_text, args.figures, embed_base64=True)

    with tempfile.TemporaryDirectory() as tmp:
        html_path = Path(tmp) / "manuscript.html"
        html_path.write_text(html_text, encoding="utf-8")

        subprocess.run(
            [
                chrome,
                "--headless=new",
                "--disable-gpu",
                f"--user-data-dir={Path(tmp) / 'chrome-profile'}",
                "--no-pdf-header-footer",
                f"--print-to-pdf={args.out_pdf.resolve()}",
                html_path.as_uri(),
            ],
            check=True,
        )
        if not args.no_docx:
            subprocess.run(
                ["textutil", "-convert", "docx", str(html_path), "-output", str(args.out_docx.resolve())],
                check=True,
            )
    print(f"Wrote {args.out_pdf}" + ("" if args.no_docx else f" and {args.out_docx}"))


if __name__ == "__main__":
    main()
