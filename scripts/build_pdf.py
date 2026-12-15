"""Build a submission-format PDF from the doc's markdown export.
Rules (DrivenData problem description): Letter or A4, margins >= 1 inch, font >= 11 pt,
>= single spacing, figures count toward their section. Each top-level section (##) starts a
new page so its page count can be checked against its limit.
Usage: python build_pdf.py IN.md OUT.pdf FIGURE.png"""
import re, sys, markdown, weasyprint

src, out, fig = sys.argv[1:4]
md = open(src).read()
md = md.replace("&#91;image: Figure 1\\]", f"![Figure 1]({fig})")
md = re.sub(r"^(## .+)$", r'<div class="pb"></div>\n\n\1', md, flags=re.M)
md = md.replace('<div class="pb"></div>\n\n## Proposed research', "## Proposed research", 1)
html = markdown.markdown(md, extensions=["tables", "sane_lists"])
css = """
@page { size: letter; margin: 1in; @bottom-center { content: counter(page); font-size: 11pt; } }
body { font-family: 'Liberation Serif', 'DejaVu Serif', serif; font-size: 11pt; line-height: 1.15; }
h1 { font-size: 14pt; margin: 0 0 4pt; } h2 { font-size: 12.5pt; margin: 8pt 0 3pt; }
h3 { font-size: 11.5pt; margin: 6pt 0 2pt; } p, li { margin: 0 0 4pt; } ul, ol { margin: 0 0 4pt; padding-left: 16pt; }
img { width: 100%; } table { border-collapse: collapse; font-size: 11pt; width: 100%; }
td, th { border: 0.5pt solid #999; padding: 2pt 4pt; vertical-align: top; text-align: left; }
.pb { page-break-before: always; }
a { color: #1a4f9c; text-decoration: none; }
"""
doc = weasyprint.HTML(string=f"<html><body>{html}</body></html>", base_url="/").render(stylesheets=[weasyprint.CSS(string=css)])
doc.write_pdf(out)
# page count per section
pages = []
for i, p in enumerate(doc.pages):
    txt = []
    def walk(box):
        if hasattr(box, "text") and box.text: txt.append(box.text)
        for c in getattr(box, "children", []) or []: walk(c)
    walk(p._page_box)
    pages.append(" ".join(txt))
secs = ["Proposed research", "Phase 2 plan", "AI use statement", "References"]
start = {s: next(i for i, t in enumerate(pages) if s in t) for s in secs}
for j, s in enumerate(secs):
    end = (start[secs[j + 1]] if j + 1 < len(secs) else len(pages))
    print(f"{s}: pages {start[s]+1}-{end} ({end-start[s]} page(s))")
print("total pages", len(pages))
