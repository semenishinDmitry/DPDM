#!/usr/bin/env python3
"""Build the Russian monograph from editable Markdown, real CSV data and SVGs.
Requires reportlab, matplotlib, svglib, pymupdf, numpy; no TeX installation.
"""
import argparse
import hashlib
import html
import io
import json
import os
from pathlib import Path
import re
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'docs/research/monograph'
OUTPUT = ROOT / 'docs/research/DPDM_Physics_and_Numerical_Methods.pdf'
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / 'build-monograph/mpl-cache'))
import matplotlib
matplotlib.use('Agg')
from matplotlib import mathtext
from matplotlib.font_manager import FontProperties
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (BaseDocTemplate, PageTemplate, Frame, Paragraph, Spacer,
    PageBreak, KeepTogether, Table, TableStyle, Flowable, Image)
from reportlab.platypus.tableofcontents import TableOfContents
from reportlab.graphics import renderPDF
from svglib.svglib import svg2rlg


def fonts():
    base = Path(matplotlib.get_data_path()) / 'fonts/ttf'
    for name, filename in [('Body','DejaVuSerif.ttf'),('Bold','DejaVuSerif-Bold.ttf'),('Italic','DejaVuSerif-Italic.ttf'),('Mono','DejaVuSansMono.ttf')]:
        pdfmetrics.registerFont(TTFont(name, str(base/filename)))
    pdfmetrics.registerFontFamily('Body', normal='Body', bold='Bold', italic='Italic', boldItalic='Bold')


class Vector(Flowable):
    def __init__(self, path, maxwidth=466, maxheight=365):
        super().__init__()
        self.drawing=svg2rlg(str(path))
        if self.drawing is None:
            raise ValueError('Unreadable SVG '+str(path))
        scale=min(maxwidth/self.drawing.width,maxheight/self.drawing.height)
        self.width=self.drawing.width*scale
        self.height=self.drawing.height*scale
        self.scale=scale
        self.hAlign='CENTER'
    def draw(self):
        self.canv.saveState()
        self.canv.scale(self.scale,self.scale)
        renderPDF.draw(self.drawing,self.canv,0,0)
        self.canv.restoreState()


class Equation(Vector):
    def __init__(self, formula, number):
        cache=ROOT/'build-monograph/equations'; cache.mkdir(parents=True,exist_ok=True)
        path=cache/(hashlib.sha256(formula.encode()).hexdigest()+'.svg')
        if not path.exists():
            mathtext.math_to_image('$'+formula+'$',path,format='svg',prop=FontProperties(size=13),dpi=200)
        super().__init__(path, maxwidth=420,maxheight=90)
        self.number=number
        # Mathematics keeps a consistent 13-point design size: never enlarge
        # a short formula merely to fill the available line width.
        self.scale=min(1.0,self.scale)
        self.width=466
        self.height=max(self.drawing.height*self.scale,20)+12
    def draw(self):
        self.canv.saveState()
        self.canv.translate(10+(420-self.drawing.width*self.scale)/2,6)
        self.canv.scale(self.scale,self.scale)
        renderPDF.draw(self.drawing,self.canv,0,0)
        self.canv.restoreState()
        self.canv.setFont('Body',9)
        self.canv.drawRightString(466,8,'('+self.number+')')


class Monograph(BaseDocTemplate):
    def afterFlowable(self, flowable):
        if isinstance(flowable,Paragraph) and hasattr(flowable,'_bookmark') and flowable.style.name in ('Chapter','Section'):
            level=0 if flowable.style.name=='Chapter' else 1
            text=flowable.getPlainText(); key=flowable._bookmark
            self.canv.bookmarkPage(key)
            self.canv.addOutlineEntry(text,key,level=level,closed=(level==0))
            self.notify('TOCEntry',(level,text,self.page,key))


def page(canvas, doc):
    canvas.setTitle('DPDM: физика, численные методы и независимый научный аудит')
    canvas.setAuthor('DPDM — техническая научная монография')
    canvas.setSubject('Протопланетная пыль; независимая верификация редуцированных моделей')
    if doc.page>1:
        canvas.setStrokeColor(colors.HexColor('#c0c8cf'))
        canvas.line(62,43,A4[0]-62,43)
        canvas.setFont('Body',8)
        canvas.setFillColor(colors.HexColor('#52616b'))
        canvas.drawString(62,29,'DPDM  •  Научный аудит и вычислительная физика')
        canvas.drawRightString(A4[0]-62,29,str(doc.page))


def build():
    fonts(); SOURCE.mkdir(parents=True,exist_ok=True)
    sources=sorted(SOURCE.glob('[0-9][0-9]_*.md'))
    if len(sources)<17:
        raise RuntimeError('Expected all 16 chapters plus appendices')
    styles={
      'body':ParagraphStyle('BodyText',fontName='Body',fontSize=10.5,leading=15.5,spaceAfter=7,firstLineIndent=13,alignment=TA_LEFT),
      'chapter':ParagraphStyle('Chapter',fontName='Bold',fontSize=19,leading=25,spaceAfter=18,textColor=colors.HexColor('#17344b'),keepWithNext=True),
      'section':ParagraphStyle('Section',fontName='Bold',fontSize=12.5,leading=18,spaceBefore=14,spaceAfter=8,keepWithNext=True,textColor=colors.HexColor('#235872')),
      'caption':ParagraphStyle('Caption',fontName='Body',fontSize=8.5,leading=12,spaceBefore=6,spaceAfter=15),
      'small':ParagraphStyle('Small',fontName='Body',fontSize=8,leading=11,spaceAfter=4),
    }
    labels={}; chapter=0; ne=nf=nt=0
    for source in sources:
        for line in source.read_text().splitlines():
            if line.startswith('# '):
                match=re.match(r'# (\d+)\.',line)
                chapter=int(match[1]) if match else 17
                ne=nf=nt=0
            elif line.startswith('EQ|'):
                ne+=1; labels['eq:'+line.split('|')[1]]=(f'{chapter}.{ne}','eq-'+line.split('|')[1])
            elif line.startswith('FIG|'):
                nf+=1; labels['fig:'+line.split('|')[1]]=(f'{chapter}.{nf}','fig-'+line.split('|')[1])
            elif line.startswith('TABLE|'):
                nt+=1; labels['tab:'+line.split('|')[1]]=(f'{chapter}.{nt}','tab-'+line.split('|')[1])
    def markup(text):
        escaped=html.escape(text.replace('—','-').replace('–','-').replace('‑','-'))
        escaped=re.sub(r'\*\*(.+?)\*\*',r'<b>\1</b>',escaped)
        escaped=re.sub(r'`(.+?)`',r'<font name="Mono" size="8.5">\1</font>',escaped)
        def ref(match):
            key=match[1]+':'+match[2]
            number,anchor=labels[key]
            label={'eq':'формула','fig':'рис.','tab':'табл.'}[match[1]]
            return f'<link href="#{anchor}" color="#235872">{label} {number}</link>'
        escaped=re.sub(r'@(eq|fig|tab):([a-zA-Z0-9_-]+)',ref,escaped)
        escaped=re.sub(r'\[([A-Z][A-Z0-9]+)\]',r'<link href="#bib-\1" color="#235872">[\1]</link>',escaped)
        return escaped
    def para(text,style='body'): return Paragraph(markup(text),styles[style])
    story=[]
    story.extend([Spacer(1,55),Paragraph('DPDM',ParagraphStyle('Title',fontName='Bold',fontSize=43,leading=50,textColor=colors.HexColor('#17344b'))),Spacer(1,22),
      Paragraph('Физика протопланетной пыли<br/>и численные методы',ParagraphStyle('Subtitle',fontName='Bold',fontSize=25,leading=33)),Spacer(1,22),
      para('Независимый научный аудит, воспроизводимые эксперименты и критическое руководство по редуцированным моделям'),Spacer(1,35),
      para('Техническая монография на русском языке. 9 ноября 2026 года.'),
      para('Рабочий репозиторий DPDM. Базовая ревизия dd3d51b; существующие незакоммиченные изменения сохранены. Результаты относятся к состоянию после аудиторских исправлений.'),
      Spacer(1,25),para('Проверка вычислений не равна физической валидации. В документе отдельно отмечены аналитически проверенные пределы, модельные предположения и отсутствующая наблюдательная проверка.'),PageBreak()])
    story.append(Paragraph('Оглавление',styles['chapter']))
    toc=TableOfContents();toc.levelStyles=[ParagraphStyle('TOC0',fontName='Body',fontSize=10,leading=15,spaceBefore=7),ParagraphStyle('TOC1',fontName='Body',fontSize=8.5,leading=12,leftIndent=15)]
    story.extend([toc,PageBreak()])
    bookmarks=0; source_manifest={}
    for source in sources:
        source_manifest[source.name]=hashlib.sha256(source.read_bytes()).hexdigest()
        lines=source.read_text().splitlines(); index=0; buffer=[]
        def flush():
            if buffer:
                story.append(para(' '.join(buffer))); buffer.clear()
        while index<len(lines):
            line=lines[index].strip(); index+=1
            if not line: flush(); continue
            if line == 'PAGEBREAK':
                flush();story.append(PageBreak())
            elif line.startswith('# '):
                flush()
                if story and not isinstance(story[-1],PageBreak): story.append(PageBreak())
                heading=Paragraph(markup(line[2:]),styles['chapter']); bookmarks+=1;heading._bookmark=f'chapter-{bookmarks}';story.append(heading)
            elif line.startswith('## '):
                flush();heading=Paragraph(markup(line[3:]),styles['section']);bookmarks+=1;heading._bookmark=f'section-{bookmarks}';story.append(heading)
            elif line.startswith('EQ|'):
                flush();_,key,formula=line.split('|',2);number,anchor=labels['eq:'+key]
                story.append(KeepTogether([Paragraph(f'<a name="{anchor}"/>',styles['small']),Equation(formula,number)]))
            elif line.startswith('FIG|'):
                flush();_,key,filename,caption=line.split('|',3);number,anchor=labels['fig:'+key];path=SOURCE/'figures'/filename
                if not path.exists(): raise FileNotFoundError(path)
                visual=Vector(path) if path.suffix=='.svg' else Image(str(path))
                if path.suffix!='.svg':
                    scale=min(466/visual.imageWidth,325/visual.imageHeight);visual.drawWidth=visual.imageWidth*scale;visual.drawHeight=visual.imageHeight*scale
                story.append(KeepTogether([Paragraph(f'<a name="{anchor}"/>',styles['small']),visual,para('Рисунок '+number+'. '+caption,'caption')]))
            elif line.startswith('TABLE|'):
                flush();_,key,caption=line.split('|',2);number,anchor=labels['tab:'+key];rows=[]
                while index<len(lines) and lines[index].strip().startswith('|'):
                    row=[c.strip() for c in lines[index].strip().strip('|').split('|')];index+=1
                    if all(re.fullmatch(r'[-: ]+',c) for c in row):continue
                    rows.append([para(c,'small') for c in row])
                if not rows:raise ValueError('Empty table '+key)
                table=Table(rows,colWidths=[466/len(rows[0])]*len(rows[0]),repeatRows=1,hAlign='LEFT')
                table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e9eff4')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.5,colors.HexColor('#617d91')),('LINEBELOW',(0,1),(-1,-1),.2,colors.HexColor('#d8dfe5')),('LEFTPADDING',(0,0),(-1,-1),6),('RIGHTPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6)]))
                story.extend([Paragraph(f'<a name="{anchor}"/>',styles['small']),para('Таблица '+number+'. '+caption,'caption'),table,Spacer(1,10)])
            elif line.startswith('BIB|'):
                flush();_,key,text=line.split('|',2)
                story.append(Paragraph(f'<a name="bib-{key}"/><b>[{key}]</b> '+html.escape(text),styles['small']))
            else: buffer.append(line)
        flush()
    OUTPUT.parent.mkdir(parents=True,exist_ok=True)
    doc=Monograph(str(OUTPUT),pagesize=A4,leftMargin=62,rightMargin=62,topMargin=58,bottomMargin=57)
    doc.addPageTemplates(PageTemplate(id='main',frames=[Frame(62,57,471,727,leftPadding=0,rightPadding=0,topPadding=0,bottomPadding=0)],onPage=page))
    doc.multiBuild(story)
    import fitz
    pdf=fitz.open(OUTPUT)
    checks={'pages':len(pdf),'source_sha256':source_manifest,'pdf_sha256':hashlib.sha256(OUTPUT.read_bytes()).hexdigest(),'searchable_characters':sum(len(p.get_text()) for p in pdf),'toc_entries':len(pdf.get_toc())}
    if checks['searchable_characters']<20000:raise RuntimeError('Insufficient searchable text')
    (SOURCE/'build_report.json').write_text(json.dumps(checks,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(checks,indent=2,ensure_ascii=False))


if __name__=='__main__':build()
