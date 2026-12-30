#!/usr/bin/env python3
"""
Build the submission-ready bioRxiv/medRxiv v2 HTML and PDF manuscript from
manuscript_biorxiv_v2.md using clean clinical-journal typography, landscape
tables, crisp embedded 300-DPI figures, and safe nested bold/italic parsing.
"""
import html
import os
import re
import shutil
import subprocess
from pathlib import Path

BASE = Path("/Volumes/NVME/kawasaki/preprint_biorxiv_v2")
MD_PATH = BASE / "manuscript_biorxiv_v2.md"
HTML_PATH = BASE / "manuscript_biorxiv_v2.html"
PDF_PATH = BASE / "Kawasaki_Disease_Preprint_bioRxiv_v2.pdf"
S1_SRC = Path("/Volumes/NVME/kawasaki/outputs/negative_and_null_ledger.csv")
S1_DST = BASE / "Supplementary_Table_S1_Negative_Null_Ledger.csv"


def inline_fmt(s: str) -> str:
    """Safely convert Markdown inline formatting (including italic inside bold)."""
    # Preserve explicit HTML <sup>/<sub> tags from Markdown
    s = (
        s.replace("<sup>", "\x00SUP\x00")
        .replace("</sup>", "\x00/SUP\x00")
        .replace("<sub>", "\x00SUB\x00")
        .replace("</sub>", "\x00/SUB\x00")
    )
    s = html.escape(s)
    s = (
        s.replace("\x00SUP\x00", "<sup>")
        .replace("\x00/SUP\x00", "</sup>")
        .replace("\x00SUB\x00", "<sub>")
        .replace("\x00/SUB\x00", "</sub>")
    )
    # Remove any stray code backticks cleanly without gray pills
    s = re.sub(r"`([^`]+)`", r"\1", s)
    # Convert **bold** first (allowing *italic* inside bold!)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    # Then convert *italic* safely (never matching across spaces at boundaries)
    s = re.sub(r"(?<!\*)\*(?!\s)([^*]+?)(?<!\s)\*(?!\*)", r"<em>\1</em>", s)
    # Auto-link bare https URLs cleanly
    s = re.sub(
        r"(https?://[^\s<)]+)",
        r'<a href="\1">\1</a>',
        s,
    )
    return s


def polish_table_cell(s: str) -> str:
    s = inline_fmt(s)
    s = re.sub(r"\bp\s*=\s*", "<em>P</em> = ", s)
    s = re.sub(r"\bp\s*&lt;\s*", "<em>P</em> &lt; ", s)
    s = re.sub(r"\bP\s*=\s*", "<em>P</em> = ", s)
    s = re.sub(r"\bP\s*&lt;\s*", "<em>P</em> &lt; ", s)
    s = re.sub(r"\bq\s*=\s*", "<em>q</em> = ", s)
    s = re.sub(r"(?<=[\s(;/])-(\d)", "−\\1", s)
    s = re.sub(r"^-(\d)", "−\\1", s)
    return s


def main():
    if S1_SRC.exists():
        shutil.copy2(S1_SRC, S1_DST)

    lines = MD_PATH.read_text(encoding="utf-8").splitlines()
    n = len(lines)

    # Parse title & frontmatter before ## Abstract
    title_html = ""
    meta_lines = []
    i = 0
    while i < n:
        s = lines[i].strip()
        if s.startswith("## Abstract"):
            break
        if s.startswith("# "):
            title_html = inline_fmt(s[2:].strip())
        elif s and s != "---":
            meta_lines.append(s)
        i += 1

    # Format frontmatter cleanly
    running_html = ""
    author_html = ""
    affils = []
    corresp_html = ""
    for ml in meta_lines:
        if ml.startswith("**Running Title:**"):
            running_html = inline_fmt(ml)
        elif ml.startswith("**Authors:**"):
            author_html = inline_fmt(ml.replace("**Authors:**", "").strip())
        elif ml.startswith("**Affiliations:**"):
            continue
        elif "Corresponding author" in ml:
            corresp_html = inline_fmt(ml)
        else:
            affils.append(inline_fmt(ml))

    body_parts = []
    in_abstract = False
    in_refs = False
    in_ul = False
    in_ol = False

    def close_lists():
        nonlocal in_ul, in_ol
        if in_ul:
            body_parts.append("</ul>")
            in_ul = False
        if in_ol:
            body_parts.append("</ol>")
            in_ol = False

    while i < n:
        raw = lines[i]
        s = raw.strip()
        if not s:
            close_lists()
            i += 1
            continue
        if s == "---":
            close_lists()
            i += 1
            continue

        # Headings
        m_h = re.match(r"^(#{2,4})\s+(.*)$", s)
        if m_h:
            close_lists()
            lvl = len(m_h.group(1))
            htxt = m_h.group(2).strip()
            if htxt == "Abstract":
                in_abstract = True
                body_parts.append('<section class="abstract-box"><h2 class="sec-h1 abstract-h">Abstract</h2>')
            elif htxt == "1. Introduction":
                if in_abstract:
                    body_parts.append("</section>")
                    in_abstract = False
                body_parts.append(f'<div class="page-break"></div><h2 class="sec-h1">{inline_fmt(htxt)}</h2>')
            elif htxt == "Declarations":
                body_parts.append(f'<div class="page-break"></div><h2 class="sec-h1">{inline_fmt(htxt)}</h2>')
            elif htxt == "References":
                in_refs = True
                body_parts.append(f'<div class="page-break"></div><h2 class="sec-h1">{inline_fmt(htxt)}</h2><ol class="ref-list">')
            elif lvl == 2:
                body_parts.append(f'<h2 class="sec-h1">{inline_fmt(htxt)}</h2>')
            elif lvl == 3:
                body_parts.append(f'<h3 class="sec-h2">{inline_fmt(htxt)}</h3>')
            else:
                body_parts.append(f'<h4 class="sec-h3">{inline_fmt(htxt)}</h4>')
            i += 1
            continue

        # References numbered items
        if in_refs:
            m_ref = re.match(r"^\d+\.\s+(.*)$", s)
            if m_ref:
                body_parts.append(f"<li>{inline_fmt(m_ref.group(1))}</li>")
                i += 1
                continue

        # Figures: ![Figure N](figures/...) followed by caption line
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", s)
        if m_img:
            close_lists()
            alt, src = m_img.group(1), m_img.group(2)
            cap_html = ""
            j = i + 1
            while j < n and not lines[j].strip():
                j += 1
            if j < n and lines[j].strip().startswith("**Figure "):
                cap_html = inline_fmt(lines[j].strip())
                i = j
            body_parts.append(
                f'<figure class="fig-block">'
                f'  <img src="{html.escape(src)}" alt="{html.escape(alt)}" />'
                f'  <figcaption>{cap_html}</figcaption>'
                f"</figure>"
            )
            i += 1
            continue

        # Markdown pipe tables -> crisp landscape table pages
        if s.startswith("|") and i + 1 < n and re.match(r"^\|[\s:|-]+\|$", lines[i + 1].strip()):
            close_lists()
            headers = [c.strip() for c in s.strip("|").split("|")]
            i += 2
            rows = []
            while i < n and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            # Capture trailing *Table N. ...* caption line
            t_cap = ""
            j = i
            while j < n and not lines[j].strip():
                j += 1
            if j < n and re.match(r"^\*?Table\s+\d+\.", lines[j].strip()):
                raw_cap = lines[j].strip()
                if raw_cap.startswith("*") and raw_cap.endswith("*"):
                    raw_cap = raw_cap[1:-1].strip()
                t_cap = inline_fmt(raw_cap)
                i = j + 1
            th_html = "".join(f"<th>{polish_table_cell(c)}</th>" for c in headers)
            tr_list = []
            for r in rows:
                tds = "".join(f"<td>{polish_table_cell(c)}</td>" for c in r)
                tr_list.append(f"<tr>{tds}</tr>")
            tbl_cls = "data-table tbl-dense" if len(headers) >= 6 or len(rows) >= 10 else "data-table"
            body_parts.append(
                f'<div class="landscape-table-wrap">'
                f'  <div class="table-title">{t_cap}</div>'
                f'  <table class="{tbl_cls}">'
                f'    <thead><tr>{th_html}</tr></thead>'
                f'    <tbody>{"".join(tr_list)}</tbody>'
                f"  </table>"
                f"</div>"
            )
            continue

        # Bullet / numbered lists outside References
        m_ul = re.match(r"^[-*]\s+(.*)$", s)
        if m_ul:
            if in_ol:
                body_parts.append("</ol>")
                in_ol = False
            if not in_ul:
                body_parts.append('<ul class="body-list">')
                in_ul = True
            body_parts.append(f"<li>{inline_fmt(m_ul.group(1))}</li>")
            i += 1
            continue

        m_ol = re.match(r"^\d+\.\s+(.*)$", s)
        if m_ol:
            if in_ul:
                body_parts.append("</ul>")
                in_ul = False
            if not in_ol:
                body_parts.append('<ol class="body-list">')
                in_ol = True
            body_parts.append(f"<li>{inline_fmt(m_ol.group(1))}</li>")
            i += 1
            continue

        # Normal paragraph
        close_lists()
        cls = "keywords" if s.startswith("**Keywords:**") else "body-p"
        body_parts.append(f'<p class="{cls}">{inline_fmt(s)}</p>')
        i += 1

    close_lists()
    if in_refs:
        body_parts.append("</ol>")
    if in_abstract:
        body_parts.append("</section>")

    affils_html = "\n".join(f'  <p class="affil-line">{a}</p>' for a in affils)

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>A Two-Arm Architecture of Kawasaki Disease</title>
<style>
  @page {{
    size: letter portrait;
    margin: 0.82in 0.82in 0.82in 0.82in;
    @top-left {{
      content: "KAWASAKI DISEASE  /  ORIGINAL RESEARCH";
      font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
      font-size: 7.4pt;
      font-weight: 600;
      letter-spacing: 0.08em;
      color: #116967;
    }}
    @bottom-left {{
      content: "ZILONG WU  •  MANUSCRIPT";
      font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
      font-size: 7.4pt;
      letter-spacing: 0.06em;
      color: #5b6b79;
    }}
    @bottom-right {{
      content: counter(page);
      font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
      font-size: 8pt;
      font-weight: 600;
      color: #123953;
    }}
  }}

  @page :first {{
    @top-left {{ content: ""; }}
    @top-center {{ content: ""; }}
    @top-right {{ content: ""; }}
  }}

  @page landscape_page {{
    size: letter landscape;
    margin: 0.58in 0.62in 0.62in 0.62in;
    @top-left {{
      content: "KAWASAKI DISEASE  /  ORIGINAL RESEARCH";
      font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
      font-size: 7.4pt;
      font-weight: 600;
      letter-spacing: 0.08em;
      color: #116967;
    }}
    @bottom-left {{
      content: "ZILONG WU  •  MANUSCRIPT";
      font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
      font-size: 7.4pt;
      letter-spacing: 0.06em;
      color: #5b6b79;
    }}
    @bottom-right {{
      content: counter(page);
      font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
      font-size: 8pt;
      font-weight: 600;
      color: #123953;
    }}
  }}

  * {{ box-sizing: border-box; }}

  body {{
    font-family: Georgia, "Times New Roman", "PingFang SC", "Hiragino Sans GB", "Songti SC", serif;
    font-size: 9.8pt;
    line-height: 1.52;
    color: #1b2835;
    margin: 0;
    padding: 0;
    -webkit-font-smoothing: antialiased;
  }}

  a {{ color: #116967; text-decoration: none; }}

  /* Header */
  .manuscript-header {{
    border-top: 3px solid #116967;
    padding-top: 9pt;
    margin-bottom: 10pt;
    border-bottom: 1px solid #cfd9df;
    padding-bottom: 8pt;
  }}

  .article-tag {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 7.6pt;
    font-weight: 700;
    letter-spacing: 0.12em;
    text-transform: uppercase;
    color: #116967;
    margin-bottom: 4pt;
  }}

  h1.paper-title {{
    font-family: Georgia, "Times New Roman", serif;
    font-size: 15.2pt;
    line-height: 1.24;
    font-weight: 700;
    color: #123953;
    margin: 0 0 7pt 0;
  }}

  .author-line {{
    font-family: "Helvetica Neue", Helvetica, Arial, "PingFang SC", sans-serif;
    font-size: 9.8pt;
    font-weight: 600;
    color: #1b2835;
    margin: 0 0 3pt 0;
  }}

  .affil-line {{
    font-family: "Helvetica Neue", Helvetica, Arial, "PingFang SC", sans-serif;
    font-size: 8.3pt;
    line-height: 1.35;
    color: #3f5060;
    margin: 1pt 0;
  }}

  .running-title {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 7.9pt;
    color: #5b6b79;
    margin: 4pt 0 0 0;
  }}

  /* Abstract */
  .abstract-box {{
    background: #f5f9f9;
    border-left: 3px solid #116967;
    padding: 8pt 12pt 7pt 12pt;
    margin: 8pt 0 6pt 0;
  }}

  .abstract-h {{
    margin-top: 0 !important;
    border-bottom: none !important;
    padding-bottom: 1pt !important;
    margin-bottom: 4pt !important;
  }}

  .abstract-box p.body-p {{
    font-size: 9.0pt;
    line-height: 1.43;
    margin: 0 0 4.8pt 0;
  }}

  p.keywords {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 8.1pt;
    line-height: 1.38;
    color: #3f5060;
    margin: 5pt 0 0 0;
  }}

  /* Headings */
  h2.sec-h1 {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 12pt;
    font-weight: 700;
    color: #123953;
    border-bottom: 1.2px solid #d5e1e6;
    padding-bottom: 2.5pt;
    margin: 16pt 0 7pt 0;
    break-after: avoid;
    page-break-after: avoid;
  }}

  h3.sec-h2 {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 10.2pt;
    font-weight: 700;
    color: #116967;
    margin: 12pt 0 4.5pt 0;
    break-after: avoid;
    page-break-after: avoid;
  }}

  h4.sec-h3 {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 9.4pt;
    font-weight: 700;
    color: #1f497d;
    margin: 9pt 0 3.5pt 0;
    break-after: avoid;
    page-break-after: avoid;
  }}

  p.body-p {{
    margin: 0 0 7pt 0;
    text-align: justify;
    hyphens: auto;
    orphans: 3;
    widows: 3;
  }}

  .body-list {{
    margin: 4pt 0 8pt 0;
    padding-left: 16pt;
  }}

  .body-list li {{
    margin-bottom: 3.5pt;
  }}

  .page-break {{
    page-break-before: always;
    break-before: page;
  }}

  /* Figures */
  figure.fig-block {{
    margin: 11pt 0 12pt 0;
    padding: 0;
    page-break-inside: avoid;
    break-inside: avoid;
  }}

  figure.fig-block img {{
    display: block;
    width: 100%;
    max-height: 7.4in;
    object-fit: contain;
    margin: 0 auto 6pt auto;
  }}

  figure.fig-block figcaption {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 8.3pt;
    line-height: 1.4;
    color: #243442;
    border-top: 0.8pt solid #d5e1e6;
    padding-top: 5pt;
    text-align: left;
  }}

  /* Landscape Tables */
  .landscape-table-wrap {{
    page: landscape_page;
    page-break-before: always;
    break-before: page;
    page-break-after: always;
    break-after: page;
  }}

  .table-title {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 10pt;
    font-weight: 700;
    color: #123953;
    margin: 0 0 7pt 0;
    padding-bottom: 4pt;
    border-bottom: 1.5px solid #116967;
    line-height: 1.35;
  }}

  table.data-table {{
    width: 100%;
    border-collapse: collapse;
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 8.0pt;
    line-height: 1.34;
    color: #1b2835;
  }}

  table.data-table.tbl-dense {{
    font-size: 7.2pt;
    line-height: 1.28;
  }}

  table.data-table thead th {{
    background: #123953;
    color: #ffffff;
    font-weight: 600;
    text-align: left;
    padding: 5pt 5.5pt;
    border-bottom: 2px solid #116967;
    vertical-align: bottom;
  }}

  table.data-table tbody td {{
    padding: 4.3pt 5.5pt;
    border-bottom: 0.6pt solid #d5e1e6;
    vertical-align: top;
  }}

  table.data-table tbody tr:nth-child(even) {{
    background: #f6f9fa;
  }}

  table.data-table tbody tr:last-child td {{
    border-bottom: 1.4pt solid #123953;
  }}

  table.data-table tbody td:first-child {{
    font-weight: 600;
    color: #123953;
  }}

  /* References */
  ol.ref-list {{
    padding-left: 19pt;
    margin: 6pt 0 0 0;
    font-size: 8.4pt;
    line-height: 1.42;
    color: #243442;
  }}

  ol.ref-list li {{
    margin-bottom: 4pt;
    padding-left: 2pt;
    text-align: left;
  }}
</style>
</head>
<body>

<header class="manuscript-header">
  <div class="article-tag">Original Research  •  Multi-Omic Forensic Audit</div>
  <h1 class="paper-title">{title_html}</h1>
  <p class="author-line">{author_html}</p>
{affils_html}
  <p class="affil-line">{corresp_html}</p>
  <p class="running-title">{running_html}</p>
</header>

{"".join(body_parts)}

</body>
</html>
"""

    HTML_PATH.write_text(full_html, encoding="utf-8")

    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    cmd = [
        chrome,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        f"file://{HTML_PATH}",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        print("Chrome STDERR:", res.stderr)
        raise RuntimeError(f"Chrome failed: {res.returncode}")

    from pypdf import PdfReader
    r = PdfReader(str(PDF_PATH))
    full_txt = "\n".join(p.extract_text() or "" for p in r.pages)
    print(f"BUILT: {PDF_PATH} ({len(r.pages)} pages, {os.path.getsize(PDF_PATH)/1e6:.2f} MB)")
    print("  Stray PROCR* check:", "PROCR*" in full_txt)
    print("  Stray -Fb check:", "-Fb" in full_txt)
    print("  Stray untreat check:", "untreat," in full_txt)
    print("  Stray controls C3 check:", "controls C3" in full_txt)
    print("  Stray 'All five met' check:", "All five met" in full_txt)
    print("  AI disclosure check:", bool(re.search(r"AI Assistance|artificial intelligence", full_txt, re.I)))
    for idx, p in enumerate(r.pages, 1):
        box = p.mediabox
        o = "L" if float(box.width) > float(box.height) else "P"
        t = (p.extract_text() or "").strip().splitlines()
        h = " | ".join(x.strip() for x in t[:2] if x.strip())[:95]
        print(f"  p.{idx:02d} [{o}] imgs={len(p.images)} | {h}")


if __name__ == "__main__":
    main()
