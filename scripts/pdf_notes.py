"""Печать коротких отчётов из Markdown. Разделитель --- начинает страницу."""
from pathlib import Path
from xml.sax.saxutils import escape

from matplotlib import get_data_path
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Image, PageBreak, Paragraph, Table, TableStyle, Spacer

fonts = Path(get_data_path()) / "fonts/ttf"
for name, file in [("Body", "DejaVuSans"), ("Bold", "DejaVuSans-Bold"), ("Head", "DejaVuSerif")]:
    pdfmetrics.registerFont(TTFont(name, str(fonts / (file+".ttf"))))

navy = "#152e46"
teal = "#08776e"


def text(line, font="Body", size=10, color=navy):
    style = ParagraphStyle(font, fontName=font, fontSize=size, leading=size*1.42,
                           spaceAfter=8, textColor=colors.HexColor(color))
    return Paragraph(escape(line), style)


def grid(rows):
    table = Table(rows, repeatRows=1, hAlign="LEFT")
    table.setStyle(TableStyle([
        ("FONTNAME", (0,0), (-1,-1), "Body"), ("FONTSIZE", (0,0), (-1,-1), 8.5),
        ("ALIGN", (1,0), (-1,-1), "RIGHT"), ("TEXTCOLOR", (0,0), (-1,-1), colors.HexColor(navy)),
        ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.HexColor("#eef4f7"), colors.white]),
        ("BACKGROUND", (0,0), (-1,0), colors.HexColor(navy)), ("TEXTCOLOR", (0,0), (-1,0), colors.white),
        ("TOPPADDING", (0,0), (-1,-1), 4), ("BOTTOMPADDING", (0,0), (-1,-1), 4)]))
    if table.wrap(490,700)[0] > 490:
        raise ValueError(f"Слишком широкая таблица {rows[0]}")
    return table


def render(path):
    if path.parent.name == "hw":
        from hw_pdf import render_hw
        return render_hw(path)

    def header(canvas, doc):
        canvas.setFont("Bold", 8)
        canvas.setFillColor(colors.HexColor(teal))
        canvas.drawString(49, 803, "ЧИСЛЕННАЯ ГАЗОДИНАМИКА     /     I СЕМЕСТР")
        canvas.drawRightString(545, 803, path.stem.upper())
        canvas.setStrokeColor(colors.HexColor("#c1d4de"))
        canvas.line(49, 794, 545, 794)
        canvas.setFont("Body", 8)
        canvas.drawString(49, 33, "Разностные методы     •     Практикум")
        canvas.drawRightString(545, 33, f"{doc.page:02d}")

    doc = SimpleDocTemplate(str(path.with_suffix(".pdf")), invariant=1, pagesize=A4, leftMargin=43,
                            rightMargin=43, topMargin=55, bottomMargin=48, title=path.stem)
    story = []
    lines = iter(path.read_text().splitlines())
    for line in lines:
        if not line:
            continue
        if line.startswith("# "):
            story.append(text(line[2:], "Head", 19))
        elif line.startswith("## "):
            story.append(text(line[3:], "Bold", 12, teal))
        elif line.startswith("> "):
            story.append(text(line[2:], "Bold", 9.5, teal))
        elif line.startswith("|"):
            rows = [line.strip("|").split("|")]
            next(lines)
            for item in lines:
                if not item.startswith("|"):
                    break
                rows.append(item.strip("|").split("|"))
            story.extend([grid(rows), Spacer(1,10)])
        elif line.startswith("!["):
            caption, image = line[2:-1].split("](")
            fig = Image(str(path.parent / image))
            height = 295 if image.endswith("viscosity.png") else 365
            scale = min(488/fig.imageWidth, height/fig.imageHeight)
            fig.drawWidth, fig.drawHeight = fig.imageWidth*scale, fig.imageHeight*scale
            story.extend([fig, text(caption, size=8, color=teal)])
        elif line == "---":
            story.append(PageBreak())
        else:
            story.append(text(line))
    doc.build(story, onFirstPage=header, onLaterPages=header)
