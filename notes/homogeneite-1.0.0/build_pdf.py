"""Build the note from its UTF-8 source. Requires ReportLab. MIT license."""
from pathlib import Path
from html import escape
import re
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, KeepTogether
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.graphics.shapes import Drawing, PolyLine, Line, String

P=Path(__file__).resolve().parent
fonts=[('C:/Windows/Fonts/segoeui.ttf','C:/Windows/Fonts/segoeuib.ttf'),
('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf','/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf')]
regular,bold=next((a,b) for a,b in fonts if Path(a).exists() and Path(b).exists())
pdfmetrics.registerFont(TTFont('Body',regular));pdfmetrics.registerFont(TTFont('Bold',bold))
body=ParagraphStyle('body',fontName='Body',fontSize=10,leading=14,spaceAfter=8)
heading=ParagraphStyle('head',parent=body,fontName='Bold',fontSize=13,leading=17,spaceBefore=12,keepWithNext=True)
title=ParagraphStyle('title',parent=heading,fontSize=22,leading=28,spaceAfter=12)
story=[]
paragraphs=(P/'NOTE.txt').read_text(encoding='utf-8').split('\n\n')
first=paragraphs.pop(0).splitlines()
story.append(Paragraph(escape(first[0]),title))
story.append(Paragraph('<br/>'.join(escape(s) for s in first[1:]),body))
for block in paragraphs:
    lines=block.splitlines()
    if re.match(r'^\d\. ',lines[0]) or lines[0] in ['Résumé','Références']:
        story.append(Paragraph(escape(lines.pop(0)),heading))
    if lines: story.append(Paragraph('<br/>'.join(escape(x) for x in lines),body))
    if block.startswith('Le gradient au point régulier'):
        fig=Drawing(470,220)
        fig.add(Line(35,35,450,35,strokeColor=HexColor('#555555')))
        fig.add(Line(35,35,35,205,strokeColor=HexColor('#555555')))
        for x in [.5,1,1.5,2]:
            px=35+(x-.5)/1.5*400
            fig.add(String(px-5,20,str(x),fontName='Body',fontSize=9))
        for y in [0,1,2,3,4]:
            py=35+y/4*160
            fig.add(String(20,py-3,str(y),fontName='Body',fontSize=9))
        for k,col in [(1,'#2458a6'),(2,'#b64922')]:
            pts=[]
            for i in range(151):
                x=.5+i/100;pts.extend([35+(x-.5)/1.5*400,35+x**(-k)/4*160])
            fig.add(PolyLine(pts,strokeColor=HexColor(col),strokeWidth=1.5))
        fig.add(String(225,180,'E / A = 1 / rho',fontName='Body',fontSize=11,fillColor=HexColor('#2458a6')))
        fig.add(String(225,160,'F_rho / A = 1 / rho²',fontName='Body',fontSize=11,fillColor=HexColor('#b64922')))
        fig.add(String(200,2,'rho (sans dimension)',fontName='Body',fontSize=9))
        story.append(KeepTogether([fig,Paragraph('Figure 1. Lois de dilatation à forme fixée. Il ne s’agit pas d’une trajectoire temporelle.',body)]))

def footer(canvas,doc):
    canvas.setFont('Body',8);canvas.setFillColor(HexColor('#555555'))
    canvas.drawString(48,27,'McCluskey | Homogénéité | 1.0.0 | 6 décembre 2026')
    canvas.drawRightString(547,27,str(doc.page))
doc=SimpleDocTemplate(str(P/'NOTE.pdf'),pagesize=(595.28,841.89),rightMargin=48,leftMargin=48,topMargin=42,bottomMargin=47,
                      title=first[0],author='François McCluskey')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
print('NOTE.pdf created')
