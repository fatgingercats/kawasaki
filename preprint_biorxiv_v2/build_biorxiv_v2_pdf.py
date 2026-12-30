#!/usr/bin/env python3
"""Build submission-ready bioRxiv/medRxiv v2 HTML + PDF manuscript from manuscript_biorxiv_v2.md."""
import html, re, shutil, subprocess
from pathlib import Path

BASE = Path("/Volumes/NVME/kawasaki/preprint_biorxiv_v2")
MD_PATH = BASE / "manuscript_biorxiv_v2.md"
HTML_PATH = BASE / "manuscript_biorxiv_v2.html"
PDF_PATH = BASE / "Kawasaki_Disease_Preprint_bioRxiv_v2.pdf"

shutil.copy2("/Volumes/NVME/kawasaki/outputs/negative_and_null_ledger.csv",
             BASE / "Supplementary_Table_S1_Negative_Null_Ledger.csv")

md_text = MD_PATH.read_text(encoding="utf-8")

def inline_fmt(s: str) -> str:
    s = s.replace("<sup>", "\x00SUP\x00").replace("</sup>", "\x00/SUP\x00")
    s = html.escape(s)
    s = s.replace("\x00SUP\x00", "<sup>").replace("\x00/SUP\x00", "</sup>")
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*\*([^*]+)\*\*\*", r"<strong><em>\1</em></strong>", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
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
    m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", stripped)
    if m_img:
        close_lists()
        alt, src = m_img.group(1), m_img.group(2)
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
    m_h = re.match(r"^(#{1,4})\s+(.*)$", stripped)
    if m_h:
        close_lists()
        lvl = len(m_h.group(1))
        out.append(f"<h{lvl}>{inline_fmt(m_h.group(2))}</h{lvl}>")
        i += 1
        continue
    if stripped.startswith("|") and i + 1 < n and re.match(r"^\|[\s:|-]+\|$", lines[i + 1].strip()):
        close_lists()
        headers = [c.strip() for c in stripped.strip("|").split("|")]
        i += 2
        rows = []
        while i < n and lines[i].strip().startswith("|"):
            rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
            i += 1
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
    if stripped.startswith("- "):
        if in_ol: out.append("</ol>"); in_ol = False
        if not in_ul: out.append("<ul>"); in_ul = True
        out.append(f"<li>{inline_fmt(stripped[2:])}</li>")
        i += 1
        continue
    m_ol = re.match(r"^(\d+)\.\s+(.*)$", stripped)
    if m_ol:
        if in_ul: out.append("</ul>"); in_ul = False
        if not in_ol: out.append("<ol>"); in_ol = True
        out.append(f"<li>{inline_fmt(m_ol.group(2))}</li>")
        i += 1
        continue
    close_lists()
    plines = [stripped]
    while i + 1 < n:
        nxt = lines[i + 1].strip()
        if not nxt or nxt.startswith(("#", "|", "- ", "![", "---")) or re.match(r"^\d+\.\s+", nxt):
            break
        plines.append(nxt)
        i += 1
    p_text = " ".join(plines)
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
  margin: 0.76in 0.76in 0.80in 0.76in;
  @bottom-center {
    content: "bioRxiv / medRxiv Preprint v2  |  Page " counter(page) " of " counter(pages);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #6B7280;
  }
}
body {
  font-family: "Georgia", "Times New Roman", serif;
  font-size: 10.0pt;
  line-height: 1.50;
  color: #111827;
  max-width: 100%;
  margin: 0;
  padding: 0;
}
h1 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 15.8pt;
  line-height: 1.26;
  font-weight: 700;
  color: #0F172A;
  margin-top: 0;
  margin-bottom: 9pt;
}
h2 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 12.0pt;
  font-weight: 700;
  color: #0F172A;
  border-bottom: 1.2px solid #CBD5E1;
  padding-bottom: 3pt;
  margin-top: 15pt;
  margin-bottom: 7pt;
  page-break-after: avoid;
}
h3 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 10.4pt;
  font-weight: 700;
  color: #1E293B;
  margin-top: 10pt;
  margin-bottom: 4pt;
  page-break-after: avoid;
}
p {
  margin-top: 0;
  margin-bottom: 7.2pt;
  text-align: justify;
  hyphens: auto;
}
p.meta {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "PingFang SC", "Hiragino Sans GB", Arial, sans-serif;
  font-size: 8.9pt;
  line-height: 1.45;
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
  font-size: 8.4pt;
  background: transparent;
  padding: 0;
  color: #1E293B;
}
ul, ol {
  margin-top: 3pt;
  margin-bottom: 7.5pt;
  padding-left: 18pt;
}
li {
  margin-bottom: 3.2pt;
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
  font-size: 7.4pt;
  line-height: 1.28;
}
th {
  background: #1E3A5F;
  color: #FFFFFF;
  font-weight: 600;
  text-align: left;
  padding: 4.2pt 4.8pt;
  border: 0.5px solid #1E3A5F;
}
th code {
  background: transparent;
  color: #FFFFFF;
  padding: 0;
}
td {
  padding: 3.6pt 4.8pt;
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
  font-size: 8.1pt;
  line-height: 1.35;
  color: #334155;
  margin-top: 4pt;
  text-align: left;
}
figure {
  margin: 11pt 0 13pt 0;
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
  font-size: 8.0pt;
  line-height: 1.36;
  color: #1F2937;
  margin-top: 5.5pt;
  text-align: justify;
}
"""

full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>A Two-Arm Architecture of Kawasaki Disease: SLAMF7 Genetics and Early-Life BCG-Amplifiable CXCR3 Immunity Converging on Infant Coronary Smooth-Muscle Vulnerability</title>
<style>{CSS}</style>
</head>
<body>
{body_html}
</body>
</html>
"""

HTML_PATH.write_text(full_html, encoding="utf-8")
print(f"Wrote {HTML_PATH} ({HTML_PATH.stat().st_size:,} bytes)")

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
