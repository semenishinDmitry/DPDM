#!/usr/bin/env python3
"""Render and structurally inspect the final monograph. Requires PyMuPDF/Pillow.
Contact sheets cover every page; representative pages are saved at reading size.
"""
import hashlib,json
from pathlib import Path
import fitz
from PIL import Image,ImageDraw
ROOT=Path(__file__).resolve().parents[2]
PDF=ROOT/'docs/research/DPDM_Physics_and_Numerical_Methods.pdf'
OUT=ROOT/'docs/research/validation/pdf_qa';OUT.mkdir(parents=True,exist_ok=True)
for pattern in ['page_*.png','contact_*.png']:
    for p in OUT.glob(pattern):p.unlink()
doc=fitz.open(PDF)
report={'pdf_sha256':hashlib.sha256(PDF.read_bytes()).hexdigest(),'pages':len(doc),'outline_entries':len(doc.get_toc()),'invalid_links':[],'out_of_page_spans':[],'replacement_characters':0,'page_text_characters':[]}
thumbs=[]
representatives={1,2,len(doc)}
for level,title,page in doc.get_toc():
    if level==1:representatives.add(page)
for i,page in enumerate(doc):
    text=page.get_text();report['replacement_characters']+=text.count('\ufffd');report['page_text_characters'].append(len(text))
    if any(word in text for word in ['Насыщаемая','Таблица 17.','функции Бернулли','Библиография']):representatives.add(i+1)
    for link in page.get_links():
        if link.get('kind')==fitz.LINK_GOTO and not 0<=link.get('page',-1)<len(doc):report['invalid_links'].append([i+1,link])
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',[]):
            for span in line['spans']:
                r=fitz.Rect(span['bbox'])
                if r.x0<0 or r.y0<0 or r.x1>page.rect.width+.1 or r.y1>page.rect.height+.1:report['out_of_page_spans'].append([i+1,span['text'],list(r)])
    pix=page.get_pixmap(matrix=fitz.Matrix(.35,.35),alpha=False)
    im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples);canvas=Image.new('RGB',(220,320),'#dde3e8');canvas.paste(im,((220-im.width)//2,15));ImageDraw.Draw(canvas).text((8,300),str(i+1),fill='black');thumbs.append(canvas)
for start in range(0,len(thumbs),15):
    sheet=Image.new('RGB',(660,1600),'white')
    for k,im in enumerate(thumbs[start:start+15]):sheet.paste(im,((k%3)*220,(k//3)*320))
    sheet.save(OUT/f'contact_{start+1:02d}_{min(start+15,len(doc)):02d}.png')
for n in sorted(representatives):doc[n-1].get_pixmap(matrix=fitz.Matrix(1.4,1.4),alpha=False).save(OUT/f'page_{n:02d}.png')
report['rendered_representative_pages']=sorted(representatives)
report['searchable_characters']=sum(report['page_text_characters'])
assert not report['invalid_links']
assert not report['out_of_page_spans']
assert report['replacement_characters']==0
assert len(doc.get_toc())>=17
assert report['searchable_characters']>80000
(OUT/'qa.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='page_text_characters'},ensure_ascii=False,indent=2))
