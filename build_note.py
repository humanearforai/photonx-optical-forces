"""Build the candidate technical note and figures from declared data, no solver run."""
from pathlib import Path
import json, re, shutil, html
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from reportlab.pdfgen import canvas
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image as RLImage, Table, TableStyle, KeepTogether
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.enums import TA_LEFT

B=Path(__file__).resolve().parent
O=B/'output';O.mkdir(exist_ok=True)
F=B/'figures';F.mkdir(exist_ok=True)
font='C:/Windows/Fonts/segoeui.ttf'
bold='C:/Windows/Fonts/segoeuib.ttf'
pdfmetrics.registerFont(TTFont('Body',font));pdfmetrics.registerFont(TTFont('Bold',bold))
pdfmetrics.registerFont(TTFont('Symbols','C:/Windows/Fonts/seguisym.ttf'))
pdfmetrics.registerFontFamily('Body',normal='Body',bold='Bold',italic='Body',boldItalic='Bold')

data=json.loads((B/'replication/results.json').read_text(encoding='utf8'))
z=np.load(B/'replication/modes_dx0.5.npz')
im=Image.new('RGB',(1600,670),'white');d=ImageDraw.Draw(im)
def txt(x,y,s,size=25,fill='#111111'):
    d.text((x,y),s,font=ImageFont.truetype(font,size),fill=fill)
idx=np.where(abs(z['x'])<=16)[0]
for j,label in enumerate(['Mode pair','Mode impair']):
    x0=110+j*800
    a=np.real(z['modes'][j][np.ix_(idx,idx)]);a=a/abs(a).max()
    aa=abs(a)[...,None];rgb=255*(1-aa)+np.where(a[...,None]>=0,np.array([44,77,150]),np.array([201,81,28]))*aa
    im.paste(Image.fromarray(np.uint8(rgb)).resize((480,480),Image.Resampling.BICUBIC),(x0,80))
    txt(x0,15,label,32);txt(x0,580,'x : −16 à +16 µm ; y : −16 à +16 µm',23)
    txt(x0,620,'Amplitude signée normalisée : bleu +1, orange −1',21)
    d.rectangle((x0,80,x0+480,560),outline='#555555',width=2)
im.save(F/'modes.png')

# Local force graph, values from the six measured solves, no interpolated physical trajectory.
im=Image.new('RGB',(1600,850),'white');d=ImageDraw.Draw(im)
txt(60,25,'Force de séparation au voisinage de 10 µm',36)
txt(60,75,'Fréquence et puissances modales maintenues ; résultats du modèle scalaire',25)
pts=[x for x in data['runs'] if x['dx_um']==.5]
pts=sorted(pts,key=lambda x:x['s_um']);ss=np.array([x['s_um'] for x in pts])
ff=np.array([x['hf_beta_s_per_um2'] for x in pts])*1e12/data['omega_rad_s']
alpha=-ff[2,1]/(ff[2,0]-ff[2,1]);mix=alpha*ff[:,0]+(1-alpha)*ff[:,1]
for panel,(ys,title,unit) in enumerate([(ff*1e8,'Modes purs','× 10⁻⁸ N/(m·W)'),(mix[:,None]*1e10,'Mélange équilibré à 10 µm','× 10⁻¹⁰ N/(m·W)')]):
    x0=120+panel*790;y0=190;w=590;h=480
    lo,hi=(-6.5,6.5) if panel==0 else (-3.2,3.2)
    def xy(x,y):return x0+(x-9.9)/.2*w,y0+(hi-y)/(hi-lo)*h
    txt(x0,125,title,28);txt(x0,160,unit,21)
    for val in np.linspace(lo,hi,5):
        yy=xy(10,val)[1];d.line((x0,yy,x0+w,yy),fill='#bbbbbb',width=1);txt(x0-78,yy-13,f'{val:.2f}',21)
    for j,col in enumerate(['#2c4d96','#c9511c'][:ys.shape[1]]):
        line=[xy(s,float(v)) for s,v in zip(ss,ys[:,j])];d.line(line,fill=col,width=4)
        for x,y in line:d.ellipse((x-6,y-6,x+6,y+6),fill=col)
    for s in [9.9,10.,10.1]:
        x=xy(s,0)[0];txt(x-25,y0+h+15,f'{s:g}',23)
    txt(x0+180,y0+h+55,'Séparation s (µm)',25)
txt(90,790,'Points calculés ; segments guides pour l’œil. La pente positive du mélange indique l’instabilité locale.',24)
im.save(F/'forces.png')

styles={
 'body':ParagraphStyle('Body',fontName='Body',fontSize=10.5,leading=15,spaceAfter=9),
 'title':ParagraphStyle('Title',fontName='Bold',fontSize=21,leading=26,spaceAfter=12),
 'sub':ParagraphStyle('Sub',fontName='Body',fontSize=12,leading=17,spaceAfter=9),
 'h':ParagraphStyle('Head',fontName='Bold',fontSize=13,leading=18,spaceBefore=14,spaceAfter=8,keepWithNext=True),
 'caption':ParagraphStyle('Caption',fontName='Body',fontSize=9,leading=12,spaceAfter=12),
}
def esc(t):
    # Use portable glyphs. Mathematical meaning is preserved.
    t=t.replace('¹ᐟ²','^(1/2)').replace('ⱼ','j').replace('ȧ','da/dt').replace('s̈','d²s/dt²').replace('−','-').replace('–','-').replace('‑','-').replace('〈','<').replace('〉','>')
    chars=pdfmetrics.getFont('Body').face.charToGlyph
    sym=pdfmetrics.getFont('Symbols').face.charToGlyph
    out=[]
    for c in t:
        if ord(c) not in chars and ord(c)>32:
            if ord(c) not in sym:raise ValueError('Missing glyph '+repr(c))
            out.append('<font name="Symbols">'+html.escape(c)+'</font>')
        else:out.append(html.escape(c))
    return ''.join(out)
def p(t,sty='body'):return Paragraph(esc(t),styles[sty])
txtsrc=(B/'NOTE_SOURCE.txt').read_text(encoding='utf8')
parts=txtsrc.split('\n\n');header=parts.pop(0).splitlines()
story=[p(header[0],'title'),p(header[1],'sub'),p(header[2]+' · '+header[3],'sub')]
for para in parts:
    lines=para.strip().splitlines()
    if not lines:continue
    if len(lines)==1 and (re.match(r'^\d+\.',lines[0]) or lines[0].isupper()):
        story.append(p(lines[0],'h'));continue
    if re.match(r'^(RÉSUMÉ|\d+\.|ANNEXE A\.|RÉFÉRENCES|MÉTADONNÉES)',lines[0]):
        story.append(p(lines[0],'h'));lines=lines[1:]
    if lines:
        if lines[0].startswith('[1]'):
            for line in lines:story.append(p(line))
        else:story.append(p(' '.join(lines)))
    if 'Ne pas ajouter de ressort' in para:
        pass
    if 'boîte est périodique, pas un domaine ouvert' in para:
        story.extend([RLImage(str(F/'modes.png'),width=480,height=201),p('Figure 1. Modes du calcul initial à s=10 µm. Le signe du champ scalaire ne représente pas une polarisation électromagnétique complète. Une phase globale de chaque mode est conventionnelle.','caption')])
    if 'en l\'absence de m, L et Ptot mesurés' in para:
        story.extend([RLImage(str(F/'forces.png'),width=480,height=255),p('Figure 2. À gauche : pair en bleu et impair en orange ; à droite : combinaison d’équilibre. Le centre est tenu fixe. La tangente du mélange est positive aux deux pas testés ; aucune trajectoire mécanique n’est simulée par cette figure.','caption')])
    if para.startswith('Les différences centrées'):
        rows=[['Grandeur à 10 µm','Pair','Impair'],['β (µm⁻¹)','14,4204506188','14,4196218336'],['β′ (µm⁻²)','−1,637259696×10⁻⁴','+1,487091955×10⁻⁴'],['F/(LP) (N/(m·W))','−5,519385459×10⁻⁸','+5,013153218×10⁻⁸'],['f′/P (N/(m²·W)), h=0,05','+0,023798760','−0,016691029']]
        rows=[[p(t,'caption') for t in row] for row in rows]
        table=Table(rows,colWidths=[210,145,145],repeatRows=1)
        table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#edf1f5')),('GRID',(0,0),(-1,-1),.5,colors.HexColor('#c5c5c5')),('VALIGN',(0,0),(-1,-1),'MIDDLE'),('LEFTPADDING',(0,0),(-1,-1),8),('RIGHTPADDING',(0,0),(-1,-1),8),('TOPPADDING',(0,0),(-1,-1),7),('BOTTOMPADDING',(0,0),(-1,-1),3)]))
        story.extend([table,Spacer(1,12)])
def page(c,doc):
    c.setFont('Body',8);c.setFillColor(colors.HexColor('#555555'))
    c.drawString(50,26,'Photon X · Note technique · 5 décembre 2026 · Version 1.0.0')
    c.drawRightString(562,26,str(doc.page))
doc=SimpleDocTemplate(str(O/'PhotonX_note_technique_1.0.0.pdf'),pagesize=(612,792),leftMargin=50,rightMargin=50,topMargin=42,bottomMargin=46,title=header[0],author='François McCluskey')
doc.build(story,onFirstPage=page,onLaterPages=page)
print(O/'PhotonX_note_technique_1.0.0.pdf')
