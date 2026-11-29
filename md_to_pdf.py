# Attribution:
# - Python-Markdown (BSD-3-Clause): https://github.com
# - WeasyPrint (BSD-3-Clause): https://github.com

import sys
import markdown
from weasyprint import HTML

CSS_STYLE = """
@page {
    size: letter;
    margin: 0.75in;
    @bottom-right {
        content: "Page " counter(page) " of " counter(pages);
        font-family: sans-serif;
        font-size: 9pt;
        color: #666666;
    }
}
body {
    font-family: "DejaVu Sans", Arial, sans-serif;
    font-size: 10pt;
    line-height: 1.5;
    color: #1f2937;
}
h1 {
    font-size: 18pt;
    color: #0f172a;
    border-bottom: 2px solid #0284c7;
    padding-bottom: 6px;
    break-after: avoid;
}
h2 {
    font-size: 13pt;
    color: #0369a1;
    margin-top: 22px;
    border-bottom: 1px solid #cbd5e1;
    padding-bottom: 3px;
    break-after: avoid;
}
h3 {
    font-size: 11pt;
    color: #1e293b;
    margin-top: 14px;
    break-after: avoid;
}
code {
    font-family: "DejaVu Sans Mono", monospace;
    font-size: 8.5pt;
    background-color: #f1f5f9;
    padding: 1px 4px;
    border-radius: 3px;
}
pre {
    background-color: #f8fafc;
    border: 1px solid #cbd5e1;
    border-left: 3px solid #0284c7;
    padding: 10px;
    border-radius: 4px;
    white-space: pre-wrap;
    word-wrap: break-word;
    break-inside: auto;
}
thead { display: table-header-group; }
tr { break-inside: avoid; }
pre code {
    background-color: transparent;
    padding: 0;
}
table {
    width: 100%;
    border-collapse: collapse;
    margin: 12px 0;
    font-size: 8.8pt;
    break-inside: auto;
}
thead { display: table-header-group; }
tr { break-inside: avoid; }
th, td {
    border: 1px solid #cbd5e1;
    padding: 6px 8px;
    text-align: left;
    vertical-align: top;
}
th {
    background-color: #e0f2fe;
    color: #0f172a;
    font-weight: bold;
}
tr:nth-child(even) {
    background-color: #f8fafc;
}
"""

def convert_md_to_pdf(md_path, pdf_path):
    with open(md_path, "r", encoding="utf-8") as f:
        md_text = f.read()

    html_body = markdown.markdown(
        md_text,
        extensions=["tables", "fenced_code", "toc"],
    )
    full_html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{CSS_STYLE}</style></head><body>{html_body}</body></html>"
    HTML(string=full_html).write_pdf(pdf_path)
    print(f"Converted {md_path} -> {pdf_path}")

if __name__ == "__main__":
    src = sys.argv.pop(1) if len(sys.argv) > 1 else "NISAR_Dam_Stability_Pipeline_Manual.md"
    dst = sys.argv.pop(1) if len(sys.argv) > 1 else "NISAR_Dam_Stability_Pipeline_Manual.pdf"
    convert_md_to_pdf(src, dst)
