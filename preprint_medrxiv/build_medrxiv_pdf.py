#!/usr/bin/env python3
"""Build a clean, submission-ready medRxiv HTML + PDF manuscript from manuscript_medrxiv.md.
Uses pure-Python markdown rendering (or python-markdown on Dudu) and Google Chrome headless PDF
for ultra-crisp typography, vector text, page numbers, and embedded 300 DPI figures.
"""
import html, re, shutil, subprocess
from pathlib import Path

BASE = Path("/Volumes/NVME/kawasaki/preprint_medrxiv")
MD_PATH = BASE / "manuscript_medrxiv.md"
HTML_PATH = BASE / "manuscript_medrxiv.html"
PDF_PATH = BASE / "Kawasaki_Disease_Preprint_medRxiv.pdf"

# Copy Supplementary Table S1 (negative_and_null_ledger.csv) into the preprint package
shutil.copy2("/Volumes/NVME/kawasaki/outputs/negative_and_null_ledger.csv",
             BASE / "Supplementary_Table_S1_Negative_Null_Ledger.csv")

md_text = MD_PATH.read_text(encoding="utf-8")

# Clean, faithful Markdown -> HTML converter (handles headings, bold, italic, inline code, tables, lists, images, horizontal rules, superscripts)
def inline_fmt(s: str) -> str:
    # Preserve raw <sup> tags
    s = s.replace("<sup>", "\x00SUP\x00").replace("</sup>", "\x00/SUP\x00")
    s = html.escape(s)
    s = s.replace("\x00SUP\x00", "<sup>").replace("\x00/SUP\x00", "</sup>")
    # Inline code
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    # Bold + italic
    s = re.sub(r"\*\*\*([^*]+)\*\*\*", r"<strong><em>\1</em></strong>", s)
    # Bold (allows nested single-asterisk italics inside bold!)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    # Italic
    s = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", s)
    return s

lines = md_text.splitlines()
out = []
i = 0
n = len(lines)
in_ul = False
in_ol = False

def close_lists():
    global in_ul, in_ol
    if in_ul: out.append("</ul>"); in_ul = False
    if in_ol: out.append("</ol>"); in_ol = False

while i < n:
    line = lines[i]
    stripped = line.strip()

    if not stripped:
        close_lists()
        i += 1
        continue

    if stripped == "---":
        close_lists()
        out.append("<hr/>")
        i += 1
        continue

    # Image: ![Alt](path)
    m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", stripped)
    if m_img:
        close_lists()
        alt, src = m_img.group(1), m_img.group(2)
        # Check if next non-empty line is figure caption starting with **Figure
        cap_html = ""
        j = i + 1
        while j < n and not lines[j].strip():
            j += 1
        if j < n and lines[j].strip().startswith("**Figure"):
            cap_html = f'<figcaption>{inline_fmt(lines[j].strip())}</figcaption>'
            i = j
        out.append(f'<figure><img src="{src}" alt="{html.escape(alt)}"/>{cap_html}</figure>')
        i += 1
        continue

    # Headings
    m_h = re.match(r"^(#{1,4})\s+(.*)$", stripped)
    if m_h:
        close_lists()
        lvl = len(m_h.group(1))
        out.append(f"<h{lvl}>{inline_fmt(m_h.group(2))}</h{lvl}>")
        i += 1
        continue

    # Markdown Table
    if stripped.startswith("|") and i + 1 < n and re.match(r"^\|[\s:|-]+\|$", lines[i + 1].strip()):
        close_lists()
        headers = [c.strip() for c in stripped.strip("|").split("|")]
        i += 2
        rows = []
        while i < n and lines[i].strip().startswith("|"):
            rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
            i += 1
        # Check if following non-empty line is *Table N. ...* caption
        cap_html = ""
        j = i
        while j < n and not lines[j].strip():
            j += 1
        if j < n and lines[j].strip().startswith("*Table"):
            cap_html = f'<p class="table-caption">{inline_fmt(lines[j].strip())}</p>'
            i = j + 1
        tbl = ['<div class="table-wrap">', '<table><thead><tr>']
        for h in headers:
            tbl.append(f"<th>{inline_fmt(h)}</th>")
        tbl.append("</tr></thead><tbody>")
        for r in rows:
            tbl.append("<tr>" + "".join(f"<td>{inline_fmt(c)}</td>" for c in r) + "</tr>")
        tbl.append("</tbody></table>")
        if cap_html: tbl.append(cap_html)
        tbl.append("</div>")
        out.append("\n".join(tbl))
        continue

    # Unordered list
    if stripped.startswith("- "):
        if in_ol: out.append("</ol>"); in_ol = False
        if not in_ul: out.append("<ul>"); in_ul = True
        out.append(f"<li>{inline_fmt(stripped[2:])}</li>")
        i += 1
        continue

    # Ordered list
    m_ol = re.match(r"^(\d+)\.\s+(.*)$", stripped)
    if m_ol:
        if in_ul: out.append("</ul>"); in_ul = False
        if not in_ol: out.append("<ol>"); in_ol = True
        out.append(f"<li>{inline_fmt(m_ol.group(2))}</li>")
        i += 1
        continue

    # Normal paragraph (collect consecutive non-blank lines that aren't special)
    close_lists()
    plines = [stripped]
    while i + 1 < n:
        nxt = lines[i + 1].strip()
        if not nxt or nxt.startswith(("#", "|", "- ", "![", "---")) or re.match(r"^\d+\.\s+", nxt):
            break
        plines.append(nxt)
        i += 1
    p_text = " ".join(plines)
    # Preserve line breaks for Affiliations block
    if plines[0].startswith("<sup>") or plines[0].startswith("**Affiliations"):
        p_html = "<br/>".join(inline_fmt(x.rstrip(" ")) for x in plines)
        out.append(f'<p class="meta">{p_html}</p>')
    elif plines[0].startswith("**Running Title") or plines[0].startswith("**Authors"):
        out.append(f'<p class="meta">{inline_fmt(p_text)}</p>')
    else:
        out.append(f"<p>{inline_fmt(p_text)}</p>")
    i += 1

close_lists()
body_html = "\n".join(out)

CSS = """
@page {
  size: letter;
  margin: 0.78in 0.78in 0.82in 0.78in;
  @bottom-center {
    content: "medRxiv Preprint Draft  |  Page " counter(page) " of " counter(pages);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #6B7280;
  }
}
body {
  font-family: "Georgia", "Times New Roman", serif;
  font-size: 10.2pt;
  line-height: 1.52;
  color: #111827;
  max-width: 100%;
  margin: 0;
  padding: 0;
}
h1 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 16.5pt;
  line-height: 1.25;
  font-weight: 700;
  color: #0F172A;
  margin-top: 0;
  margin-bottom: 10pt;
}
h2 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 12.2pt;
  font-weight: 700;
  color: #0F172A;
  border-bottom: 1.2px solid #CBD5E1;
  padding-bottom: 3pt;
  margin-top: 16pt;
  margin-bottom: 7pt;
  page-break-after: avoid;
}
h3 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 10.6pt;
  font-weight: 700;
  color: #1E293B;
  margin-top: 11pt;
  margin-bottom: 4pt;
  page-break-after: avoid;
}
p {
  margin-top: 0;
  margin-bottom: 7.5pt;
  text-align: justify;
  hyphens: auto;
}
p.meta {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 9pt;
  line-height: 1.4;
  color: #334155;
  text-align: left;
  margin-bottom: 4pt;
}
hr {
  border: none;
  border-top: 1px solid #CBD5E1;
  margin: 10pt 0;
}
code {
  font-family: "Menlo", "Consolas", monospace;
  font-size: 8.6pt;
  background: #F1F5F9;
  padding: 0.5pt 2.5pt;
  border-radius: 2pt;
  color: #0F172A;
}
ul, ol {
  margin-top: 3pt;
  margin-bottom: 8pt;
  padding-left: 18pt;
}
li {
  margin-bottom: 3.5pt;
  text-align: justify;
}
.table-wrap {
  margin: 10pt 0 12pt 0;
  page-break-inside: avoid;
}
table {
  width: 100%;
  border-collapse: collapse;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 7.6pt;
  line-height: 1.3;
}
th {
  background: #1E3A5F;
  color: #FFFFFF;
  font-weight: 600;
  text-align: left;
  padding: 4.5pt 5pt;
  border: 0.5px solid #1E3A5F;
}
th code {
  background: transparent;
  color: #FFFFFF;
  padding: 0;
}
td {
  padding: 3.8pt 5pt;
  border-bottom: 0.5px solid #CBD5E1;
  border-left: 0.3px solid #E2E8F0;
  border-right: 0.3px solid #E2E8F0;
  vertical-align: top;
}
tr:nth-child(even) td {
  background: #F8FAFC;
}
.table-caption {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.2pt;
  line-height: 1.35;
  color: #334155;
  margin-top: 4pt;
  text-align: left;
}
figure {
  margin: 12pt 0 14pt 0;
  padding: 6pt;
  border: 0.6px solid #E2E8F0;
  border-radius: 3pt;
  background: #FFFFFF;
  page-break-inside: avoid;
}
figure img {
  width: 100%;
  height: auto;
  display: block;
  margin: 0 auto;
}
figcaption {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.2pt;
  line-height: 1.38;
  color: #1F2937;
  margin-top: 6pt;
  text-align: justify;
}
"""

full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>Sixty Years of Surveillance, Ten Sequencing Projects, and Five Human Heart Atlases: A Large-Scale Multi-Omic Forensic Audit of Kawasaki Disease</title>
<style>{CSS}</style>
</head>
<body>
{body_html}
</body>
</html>
"""

HTML_PATH.write_text(full_html, encoding="utf-8")
print(f"Wrote {HTML_PATH} ({HTML_PATH.stat().st_size:,} bytes)")

# Render crisp PDF via Google Chrome headless!
chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
cmd = [
    chrome,
    "--headless=new",
    "--disable-gpu",
    "--no-sandbox",
    f"--print-to-pdf={PDF_PATH}",
    "--no-pdf-header-footer",
    f"file://{HTML_PATH}",
]
subprocess.run(cmd, check=True)
print(f"Rendered PDF: {PDF_PATH} ({PDF_PATH.stat().st_size/1e6:.2f} MB)")
