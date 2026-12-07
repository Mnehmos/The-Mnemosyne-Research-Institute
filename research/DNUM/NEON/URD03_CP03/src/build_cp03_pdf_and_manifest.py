"""
NEON-DNUM URD-03 — Publication-Grade PDF Compiler & SHA-256 Integrity Manifest Builder
======================================================================================
Converts `NEON-DNUM_URD03_CP03_REPORT.md` + inline vector SVG figures into a cleanly typeset
scholarly HTML document, renders it to `NEON-DNUM_URD03_CP03_REPORT.pdf` (plus a copy in
`NEON/THEORY/NEON-DNUM_URD03_CP03.pdf`) using Microsoft Edge headless, and computes SHA-256
hashes for every reproducible artifact in `SHA256_MANIFEST.json`.
"""

from __future__ import annotations

import hashlib
import html
import json
import re
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List

BASE_DIR = Path(__file__).resolve().parent.parent
MD_PATH = BASE_DIR / "NEON-DNUM_URD03_CP03_REPORT.md"
HTML_PATH = BASE_DIR / "NEON-DNUM_URD03_CP03_REPORT.html"
PDF_PATH = BASE_DIR / "NEON-DNUM_URD03_CP03_REPORT.pdf"
THEORY_PDF_PATH = BASE_DIR.parent / "THEORY" / "NEON-DNUM_URD03_CP03.pdf"
EDGE_EXE = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")


def tex_to_html_math(expr: str) -> str:
    """Cleanly formats inline/display TeX math expressions into crisp scholarly HTML typography (offline-safe)."""
    s = expr.strip()
    repls = [
        (r"\nabla_\mu T^{\mu\nu}", "&nabla;<sub>&mu;</sub>T<sup>&mu;&nu;</sup>"),
        (r"\dot{S}", "S&#775;"),
        (r"\dot{H}", "H&#775;"),
        (r"\ddot{\phi}", "&phi;&#776;"),
        (r"\dot{\phi}", "&phi;&#775;"),
        (r"\ddot{\beta}_\pm", "&beta;&#776;<sub>&plusmn;</sub>"),
        (r"\ddot{\beta}", "&beta;&#776;"),
        (r"\dot{\beta}_+", "&beta;&#775;<sub>+</sub>"),
        (r"\dot{\beta}_-", "&beta;&#775;<sub>&minus;</sub>"),
        (r"\dot{\beta}_\pm", "&beta;&#775;<sub>&plusmn;</sub>"),
        (r"\dot{\beta}", "&beta;&#775;"),
        (r"\dot{\alpha}", "&alpha;&#775;"),
        (r"\dot{\rho}_r", "&rho;&#775;<sub>r</sub>"),
        (r"\dot{\rho}_m", "&rho;&#775;<sub>m</sub>"),
        (r"\dot{\Pi}", "&Pi;&#775;"),
        (r"\ddot{u}_k", "u&#776;<sub>k</sub>"),
        (r"\dot{u}_k", "u&#775;<sub>k</sub>"),
        (r"\dot{u}_i", "u&#775;<sub>i</sub>"),
        (r"\dot{u}_r", "u&#775;<sub>r</sub>"),
        (r"\dot{a}", "a&#775;"),
        (r"\mathcal{P}_{\text{GIH}}", "P<sub>GIH</sub>"),
        (r"\mathcal{P}_{\text{std}}", "P<sub>std</sub>"),
        (r"\mathcal{R}_k", "R<sub>k</sub>"),
        (r"\operatorname{Tr}", "Tr"),
        (r"\operatorname{sech}", "sech"),
        (r"\partial_{\beta_\pm}", "&part;/&part;&beta;<sub>&plusmn;</sub>"),
        (r"\partial_{xx}", "&part;<sub>xx</sub>"),
        (r"\partial_x", "&part;<sub>x</sub>"),
        (r"\oint", "&conint;"),
        (r"\int_0^{t_{\text{turn},1}}", "&int;<sub>0</sub><sup>t<sub>turn,1</sub></sup>"),
        (r"\int", "&int;"),
        (r"\left\lfloor", "&lfloor;"),
        (r"\right\rfloor", "&rfloor;"),
        (r"\lfloor", "&lfloor;"),
        (r"\rfloor", "&rfloor;"),
        (r"\left(", "("), (r"\right)", ")"),
        (r"\left[", "["), (r"\right]", "]"),
        (r"\left|", "|"), (r"\right|", "|"),
        (r"\left.", ""), (r"\right.", ""),
        (r"\big(", "("), (r"\big)", ")"),
        (r"\big|", "|"), (r"\Big|", "|"),
        (r"\max", "max"), (r"\min", "min"), (r"\ln", "ln"), (r"\det", "det"), (r"\tanh", "tanh"),
        (r"\sin", "sin"), (r"\cos", "cos"), (r"\exp", "exp"), (r"\log", "log"),
        (r"\propto", "&prop;"),
        (r"\!", ""), (r"\,", "&thinsp;"), (r"\qquad", "&emsp;&emsp;"), (r"\quad", "&emsp;"),
        (r"\implies", "&rArr;"), (r"\iff", "&hArr;"), (r"\to", "&rarr;"), (r"\equiv", "&equiv;"),
        (r"\approx", "&approx;"), (r"\sim", "&sim;"), (r"\neq", "&ne;"), (r"\le", "&le;"), (r"\ge", "&ge;"),
        (r"\lesssim", "&lsim;"), (r"\gtrsim", "&gsim;"), (r"\ll", "&ll;"), (r"\gg", "&gg;"),
        (r"\times", "&times;"), (r"\cdot", "&middot;"), (r"\pm", "&plusmn;"), (r"\in", "&isin;"),
        (r"\langle", "&lang;"), (r"\rangle", "&rang;"),
        (r"\mathbb{R}", "&#8477;"),
        (r"\Lambda", "&Lambda;"), (r"\Gamma", "&Gamma;"), (r"\Omega", "&Omega;"), (r"\Delta", "&Delta;"),
        (r"\Pi", "&Pi;"), (r"\Sigma", "&Sigma;"),
        (r"\alpha", "&alpha;"), (r"\beta", "&beta;"), (r"\gamma", "&gamma;"), (r"\delta", "&delta;"),
        (r"\epsilon", "&epsilon;"), (r"\zeta", "&zeta;"), (r"\eta", "&eta;"), (r"\lambda", "&lambda;"),
        (r"\mu", "&mu;"), (r"\nu", "&nu;"), (r"\pi", "&pi;"), (r"\rho", "&rho;"), (r"\sigma", "&sigma;"),
        (r"\tau", "&tau;"), (r"\phi", "&phi;"), (r"\chi", "&chi;"),
    ]
    for a, b in repls:
        s = s.replace(a, b)
    # Strip \text{} and \mathbf{} BEFORE \frac (looping for nested braces like 10^{-9})
    for _ in range(3):
        s = re.sub(r"\\text\{([^{}]+)\}", r"\1", s)
        s = re.sub(r"\\mathbf\{([^{}]+)\}", r"<b>\1</b>", s)
        s = re.sub(r"\^\{([^{}]+)\}", r"<sup>\1</sup>", s)
        s = re.sub(r"_\{([^{}]+)\}", r"<sub>\1</sub>", s)
        s = re.sub(r"\\frac\{([^{}]+)\}\{([^{}]+)\}", r"(\1)/(\2)", s)
        s = re.sub(r"\\sqrt\{([^{}]+)\}", r"&radic;(\1)", s)
    s = re.sub(r"\^([A-Za-z0-9\+\-])", r"<sup>\1</sup>", s)
    s = re.sub(r"_([A-Za-z0-9\+\-])", r"<sub>\1</sub>", s)
    s = s.replace("{", "").replace("}", "")
    return f'<span class="math">{s}</span>'


def format_inline(text: str) -> str:
    # Protect inline math $...$ first
    parts = re.split(r"(\$[^\$]+\$)", text)
    out = []
    for p in parts:
        if p.startswith("$") and p.endswith("$") and len(p) > 2:
            out.append(tex_to_html_math(p[1:-1]))
        else:
            t = html.escape(p)
            t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
            t = re.sub(r"\*\*([^\*]+)\*\*", r"<strong>\1</strong>", t)
            t = re.sub(r"\*([^\*]+)\*", r"<em>\1</em>", t)
            out.append(t)
    return "".join(out)


def md_to_html(md_text: str) -> str:
    lines = md_text.splitlines()
    html_parts: List[str] = []
    i = 0
    in_ul = False
    in_ol = False

    def close_lists() -> None:
        nonlocal in_ul, in_ol
        if in_ul:
            html_parts.append("</ul>")
            in_ul = False
        if in_ol:
            html_parts.append("</ol>")
            in_ol = False

    while i < len(lines):
        ln = lines[i].rstrip()
        if not ln.strip():
            close_lists()
            i += 1
            continue

        # Display math $$...$$
        if ln.strip().startswith("$$") and ln.strip().endswith("$$") and len(ln.strip()) > 4:
            close_lists()
            expr = ln.strip()[2:-2]
            html_parts.append(f'<div class="math-block">{tex_to_html_math(expr)}</div>')
            i += 1
            continue

        # Horizontal rule
        if ln.strip() == "---":
            close_lists()
            html_parts.append("<hr/>")
            i += 1
            continue

        # Embedded SVG image ![caption](FIGURES/...)
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", ln.strip())
        if m_img:
            close_lists()
            cap, rel = m_img.group(1), m_img.group(2)
            svg_path = BASE_DIR / rel
            if svg_path.exists():
                svg_content = svg_path.read_text(encoding="utf-8")
                html_parts.append(f'<figure class="fig-box">{svg_content}<figcaption>{html.escape(cap)}</figcaption></figure>')
            i += 1
            continue

        # Headings
        m_h = re.match(r"^(#{1,4})\s+(.*)$", ln)
        if m_h:
            close_lists()
            lvl = len(m_h.group(1))
            cls = ' class="section-break"' if (lvl == 2 and "Discovery" in m_h.group(2)) else ""
            html_parts.append(f"<h{lvl}{cls}>{format_inline(m_h.group(2))}</h{lvl}>")
            i += 1
            continue

        # Markdown Table (split on | outside inline $...$ spans!)
        if ln.strip().startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:\-\|]+\|$", lines[i + 1].strip()):
            close_lists()
            def split_row(row_s: str) -> List[str]:
                inner = row_s.strip().strip("|")
                cells, buf, in_m = [], [], False
                for ch in inner:
                    if ch == "$":
                        in_m = not in_m
                        buf.append(ch)
                    elif ch == "|" and not in_m:
                        cells.append("".join(buf).strip())
                        buf = []
                    else:
                        buf.append(ch)
                cells.append("".join(buf).strip())
                return cells

            hdr = split_row(ln)
            html_parts.append("<table><thead><tr>" + "".join(f"<th>{format_inline(c)}</th>" for c in hdr) + "</tr></thead><tbody>")
            i += 2
            while i < len(lines) and lines[i].strip().startswith("|"):
                cells = split_row(lines[i])
                html_parts.append("<tr>" + "".join(f"<td>{format_inline(c)}</td>" for c in cells) + "</tr>")
                i += 1
            html_parts.append("</tbody></table>")
            continue

        # Bullet list
        m_ul = re.match(r"^\s*-\s+(.*)$", ln)
        if m_ul:
            if in_ol:
                html_parts.append("</ol>")
                in_ol = False
            if not in_ul:
                html_parts.append("<ul>")
                in_ul = True
            html_parts.append(f"<li>{format_inline(m_ul.group(1))}</li>")
            i += 1
            continue

        # Ordered list
        m_ol = re.match(r"^\s*\d+\.\s+(.*)$", ln)
        if m_ol:
            if in_ul:
                html_parts.append("</ul>")
                in_ul = False
            if not in_ol:
                html_parts.append("<ol>")
                in_ol = True
            html_parts.append(f"<li>{format_inline(m_ol.group(1))}</li>")
            i += 1
            continue

        # Paragraph
        close_lists()
        para = [ln.strip()]
        i += 1
        while i < len(lines) and lines[i].strip() and not re.match(r"^(#{1,4}\s|---|\||-\s|\d+\.\s|!\[|\$\$)", lines[i].strip()):
            para.append(lines[i].strip())
            i += 1
        html_parts.append(f"<p>{format_inline(' '.join(para))}</p>")

    close_lists()
    return "\n".join(html_parts)


def build_full_html(body: str) -> str:
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>NEON-DNUM URD-03 Checkpoint 03 Report</title>
<style>
  @page {{
    size: letter;
    margin: 0.65in 0.65in 0.70in 0.65in;
  }}
  body {{
    font-family: "Segoe UI", "Calibri", Arial, Helvetica, sans-serif;
    font-size: 9.8pt;
    line-height: 1.44;
    color: #111827;
    max-width: 820px;
    margin: 0 auto;
  }}
  h1 {{
    font-size: 18pt;
    color: #0f172a;
    border-bottom: 2.5px solid #1d4ed8;
    padding-bottom: 6px;
    margin-top: 0;
    margin-bottom: 6px;
  }}
  h2 {{
    font-size: 13pt;
    color: #1e3a8a;
    border-bottom: 1px solid #cbd5e1;
    padding-bottom: 3px;
    margin-top: 18px;
    margin-bottom: 8px;
    page-break-after: avoid;
  }}
  h2.section-break {{
    page-break-before: always;
  }}
  h3 {{
    font-size: 10.4pt;
    color: #1f2937;
    margin-top: 10px;
    margin-bottom: 4px;
    page-break-after: avoid;
  }}
  p {{ margin: 5px 0 7px 0; text-align: justify; }}
  ul, ol {{ margin: 4px 0 8px 0; padding-left: 20px; }}
  li {{ margin-bottom: 3px; }}
  code {{
    font-family: "Consolas", "Courier New", monospace;
    font-size: 8.6pt;
    background: #f1f5f9;
    padding: 1px 4px;
    border-radius: 3px;
    color: #0f172a;
  }}
  .math {{
    font-family: "Cambria Math", "Georgia", "Times New Roman", serif;
    font-style: italic;
  }}
  .math-block {{
    background: #f8fafc;
    border-left: 3px solid #2563eb;
    padding: 7px 12px;
    margin: 8px 0;
    text-align: center;
    font-size: 10.5pt;
    page-break-inside: avoid;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    margin: 8px 0 12px 0;
    font-size: 8.4pt;
    page-break-inside: avoid;
  }}
  th {{
    background: #1e3a8a;
    color: #ffffff;
    font-weight: 600;
    text-align: left;
    padding: 5px 6px;
    border: 1px solid #1e3a8a;
  }}
  td {{
    padding: 4px 6px;
    border: 1px solid #cbd5e1;
    vertical-align: top;
  }}
  tr:nth-child(even) td {{ background: #f8fafc; }}
  figure.fig-box {{
    margin: 10px 0 12px 0;
    padding: 6px;
    border: 1px solid #e2e8f0;
    border-radius: 4px;
    background: #ffffff;
    text-align: center;
    page-break-inside: avoid;
  }}
  figure.fig-box svg {{
    width: 100%;
    height: auto;
    display: block;
    margin: 0 auto;
  }}
  figcaption {{
    font-size: 8.5pt;
    color: #475569;
    margin-top: 4px;
    font-style: italic;
  }}
  hr {{
    border: none;
    border-top: 1px solid #cbd5e1;
    margin: 12px 0;
  }}
</style>
</head>
<body>
{body}
</body>
</html>
"""


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = md_to_html(md_text)
    full_html = build_full_html(body)
    HTML_PATH.write_text(full_html, encoding="utf-8")
    print(f"Wrote HTML: {HTML_PATH} ({HTML_PATH.stat().st_size} bytes)")

    assert EDGE_EXE.exists(), f"Microsoft Edge not found at {EDGE_EXE}"
    cmd = [
        str(EDGE_EXE),
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        HTML_PATH.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    assert res.returncode == 0 and PDF_PATH.exists(), f"Edge PDF build failed: {res.stderr}"
    # Verify PDF header
    hdr = PDF_PATH.read_bytes()[:5]
    assert hdr == b"%PDF-", f"Invalid PDF header: {hdr!r}"
    # Also place clean copy in NEON/THEORY/
    THEORY_PDF_PATH.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(PDF_PATH, THEORY_PDF_PATH)
    print(f"Rendered PDF: {PDF_PATH} ({PDF_PATH.stat().st_size} bytes) & copied to {THEORY_PDF_PATH}")

    # Build SHA256_MANIFEST.json for every tracked file in URD03_CP03/ (excluding __pycache__ & manifest itself)
    manifest: Dict[str, Dict[str, object]] = {}
    for p in sorted(BASE_DIR.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "SHA256_MANIFEST.json" and not p.name.endswith(".log"):
            rel = p.relative_to(BASE_DIR).as_posix()
            manifest[rel] = {
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
    manifest_path = BASE_DIR / "SHA256_MANIFEST.json"
    manifest_path.write_text(json.dumps({"root": "research/DNUM/NEON/URD03_CP03", "files": manifest}, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote SHA-256 manifest: {manifest_path} ({len(manifest)} files hashed)")


if __name__ == "__main__":
    main()
