"""Table 1 as a typeset PDF (Nimbus Sans = Helvetica metric clone, matching the figures)."""
import re, sys
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import mm
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import SimpleDocTemplate, Paragraph, Table, TableStyle, Spacer
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.fonts import addMapping

F = "fonts/"
pdfmetrics.registerFont(TTFont("Nimbus", F + "NimbusSans-Regular.ttf"))
pdfmetrics.registerFont(TTFont("Nimbus-Bold", F + "NimbusSans-Bold.ttf"))
addMapping("Nimbus", 0, 0, "Nimbus"); addMapping("Nimbus", 1, 0, "Nimbus-Bold")
addMapping("Nimbus", 0, 1, "Nimbus"); addMapping("Nimbus", 1, 1, "Nimbus-Bold")

INK = colors.HexColor("#1A1A1A"); MUTED = colors.HexColor("#6B6B6B")
GROUP_BG = colors.HexColor("#E3EFD6"); RULE = colors.HexColor("#3F6E32"); FLAG = colors.HexColor("#B8483A")

md = open(sys.argv[1]).read().strip().splitlines()
rows = [l for l in md if l.startswith("|")]
header = [c.strip() for c in rows[0].strip("|").split("|")]
body = [[c.strip() for c in r.strip("|").split("|")] for r in rows[2:]]


def fmt(t):
    t = t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    sub = {"₀": "0", "₂": "2", "₅₀": "50", "₅": "5"}
    t = t.replace("EC₅₀", "EC<sub>50</sub>").replace("O₂", "O<sub>2</sub>").replace("S₀", "S<sub>0</sub>").replace("I₀", "I<sub>0</sub>")
    t = re.sub(r"\b([VKE])_(max|m|p)\b", r"\1<sub>\2</sub>", t)
    t = re.sub(r"\*\(([^)]*)\)\*", lambda m: f'<font color="#B8483A">({m.group(1)})</font>', t)
    t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
    return t


base = ParagraphStyle("b", fontName="Nimbus", fontSize=7.6, leading=9.4, textColor=INK)
hdr = ParagraphStyle("h", parent=base, fontName="Nimbus-Bold", fontSize=8)
grp = ParagraphStyle("g", parent=base, fontName="Nimbus-Bold", fontSize=8, textColor=RULE)
name = ParagraphStyle("n", parent=base, fontName="Nimbus-Bold")

data = [[Paragraph(h, hdr) for h in header]]
style = [("LINEABOVE", (0, 0), (-1, 0), 1.0, RULE), ("LINEBELOW", (0, 0), (-1, 0), 0.6, RULE),
         ("VALIGN", (0, 0), (-1, -1), "TOP"), ("TOPPADDING", (0, 0), (-1, -1), 2.4),
         ("BOTTOMPADDING", (0, 0), (-1, -1), 2.4), ("LEFTPADDING", (0, 0), (-1, -1), 3.5),
         ("RIGHTPADDING", (0, 0), (-1, -1), 3.5)]
for r in body:
    i = len(data)
    if r[0].startswith("**") and not any(r[1:]):
        data.append([Paragraph(fmt(r[0]).replace("<b>", "").replace("</b>", ""), grp), "", "", "", ""])
        style += [("SPAN", (0, i), (-1, i)), ("BACKGROUND", (0, i), (-1, i), GROUP_BG)]
    else:
        data.append([Paragraph(fmt(r[0]), name)] + [Paragraph(fmt(c), base) for c in r[1:]])
        style.append(("LINEBELOW", (0, i), (-1, i), 0.25, colors.HexColor("#D9D9D9")))
style.append(("LINEBELOW", (0, len(data) - 1), (-1, len(data) - 1), 1.0, RULE))

W = letter[0] - 2 * 15 * mm
widths = [0.15, 0.31, 0.16, 0.25, 0.13]
t = Table(data, colWidths=[w * W for w in widths], repeatRows=1, style=TableStyle(style))

cap_title = ParagraphStyle("ct", parent=base, fontName="Nimbus-Bold", fontSize=10, leading=13)
cap = ParagraphStyle("c", parent=base, fontSize=8, leading=10.5, textColor=INK)
intro = md[0]
intro = re.sub(r"^\*\*Table 1\. Model parameters\.\*\*\s*", "", intro)
story = [Paragraph("Table 1. Model parameters", cap_title), Spacer(1, 2),
         Paragraph(fmt(intro) + ' Items in <font color="#B8483A">red</font> still need their source checked.', cap),
         Spacer(1, 6), t]


def footer(c, d):
    c.saveState(); c.setFont("Nimbus", 7); c.setFillColor(MUTED)
    c.drawRightString(letter[0] - 15 * mm, 10 * mm, f"Table 1, page {d.page}")
    c.restoreState()


doc = SimpleDocTemplate(sys.argv[2], pagesize=letter, leftMargin=15 * mm, rightMargin=15 * mm,
                        topMargin=14 * mm, bottomMargin=16 * mm, title="Table 1. Model parameters",
                        author="Myra Dang")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print("ok")
