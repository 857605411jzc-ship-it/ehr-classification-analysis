"""Render and verify figures and tables."""
import gc
from pathlib import Path
import argparse, csv, hashlib, json, os, re, sys, zipfile
from xml.etree import ElementTree as ET
import pypdfium2 as pdf
from PIL import Image,ImageChops
from docx import Document

if not __debug__:
    raise SystemExit("Run with checks enabled.")

def read(path):
    with path.open(encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))

def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def clean(s):
    return re.sub(r'\s+', '',s).replace('\u2212','-')

def audit_figure(root,r,labels):
    w,h=map(int,[r['width_mm'],r['height_mm']])
    tag=r['figure']
    name=f'Fig{tag}_{w}mm'
    png,tif,vec,svg=[root/(name+'.'+k)for k in ['png','tif','pdf','svg']]
    with Image.open(png)as p,Image.open(tif)as t:
        assert p.size==t.size and p.format=='PNG' and t.format=='TIFF'
        assert all(abs(v-600)<.1 for v in p.info['dpi']+t.info['dpi'])
        assert all(abs(px-mm*600/25.4)<=1 for px,mm in zip(p.size,(w,h)))
        for y in range(0, p.height, 256):
            box=(0,y,p.width,min(p.height,y+256))
            assert not ImageChops.difference(p.crop(box).convert('RGB'),t.crop(box).convert('RGB')).getbbox()
    gc.collect()
    xml=ET.parse(svg).getroot()
    assert not list(xml.iter('{http://www.w3.org/2000/svg}image'))
    for dim,k in [(w,'width'),(h,'height')]:
        assert abs(float(xml.attrib[k][:-2])-dim*72/25.4)<.001
    assert b'/Subtype /Image'not in vec.read_bytes()
    ds=pdf.PdfDocument(str(vec))
    assert len(ds)==1
    pg=ds[0]
    txt=pg.get_textpage()
    text=clean(txt.get_text_range())
    assert all(abs(pt-mm*72/25.4)<.002 for mm,pt in zip((w,h),pg.get_size()))
    selected=[z for z in labels if z['figure']==tag and int(z['width_mm'])==w]
    assert len(selected)==int(r['labels']) and min(float(z['points']) for z in selected)>=7.5
    for z in selected:
        assert clean(z['label']) in text,(name,z['label'],text)
    assert int(r['collisions_or_clipping'])==0
    for k in {
        '1':['94,458','10,762','9,845','7,628','8,965','7,356','6,977'],
        '2':['6,028','702','382','4,944','10.79%','12.66%','53.99%','93.22%','0.0445'],
        '3':['1,079','687','15','330','+10.53','+7.40','+3.12','-2.22','8.47','+5.59','-1.18'],
        '4':['12.00','5.85','57.8','94.9','58.9','91.1','10,762','250,000','2,000','98.90%','46.40%','78.80%','28.25%','47%','99.65%','1.421','1.619']
    }[tag]:
        assert k in text,(name,k,text)
    if tag=='4':
        assert text.count('0.00%')==2
        assert all(q not in text for q in ('94.54%','51.08%','35.24%'))
    txt.close()
    pg.close()
    ds.close()
    return [[f.name,f.stat().st_size,sha(f),'PASS']for f in [png,tif,vec,svg]]

def audit_tables(rep,out):
    keys=read(out/'rows.csv')
    expected_keys=read(rep/'index/table_keys.csv')
    for tab in ['1','2']:
        a=[t['ids']for t in keys if t['table']==tab]
        b=[t['ids']for t in expected_keys if t['table']==tab]
        assert a==b
    with zipfile.ZipFile(out/'tables'/'Table_2.docx')as d:
        a=ET.fromstring(d.read('word/document.xml'))
        w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
        first=a.find('.//'+w+'tbl')
        for row in first.findall(w+'tr')[:3]:
            def span(x):
                tag=x.find(w+'tcPr/'+w+'gridSpan')
                return int(tag.get(w+'val'))if tag is not None else 1
            assert [span(x) for x in row.findall(w+'tc')]==[1,2,2]
    doc=Document(out/'tables'/'Table_3.docx')
    assert len(doc.tables)==2
    a,b=doc.tables
    assert [i.cells[4].text for i in a.rows[1:]]==['2','2','1','0']
    assert [j.text for j in a.rows[-1].cells[1:4]]==['702','382','4,944']
    assert len(b.rows)==5
    for number, row in enumerate(b.rows[1:], 34):
        assert row.cells[0].text.endswith(f'[{number}]')
    assert 'in 2023.' in b.cell(3, 1).text
    assert any('B uses joint support at 72 h.' in p.text
               for p in Document(out/'tables'/'Table_2.docx').paragraphs)
    for row,(unit,required)in zip(b.rows[1:],[
        ('Respondents',['Wisk','1,559','2,309','633–1,383','804–1,383']),
        ('Outpatient notes',['Liu','4,526','1,148','68','3,310']),
        ('Person-quarters',['Steinmann','740,533','549,112','2,537','188,884']),
        ('Patients',['Yimer','188,041','7,134','196','180,711'])]):
        assert unit in row.cells[0].text
        text=' '.join(v.text for v in row.cells)
        assert all(v in text for v in required)
    assert 'ΔJ/(1 + J)²' in ''.join(q.text for q in doc.paragraphs)
    return len(keys)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--inputs',type=Path,required=True)
    args=ap.parse_args()
    root=args.inputs.resolve()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    os.environ.update(GRV_GRAPHICS_ROOT=str(root),MPLBACKEND='Agg',TMP=str(out),TEMP=str(out),TMPDIR=str(out))
    import draw,editable
    editable.run(out/'tables')
    count=audit_tables(root,out)
    draw.run(out/'figures')
    ledger=[];labels=read(out/'labels.csv')
    for r in read(out/'geometry.csv'):
        ledger+=audit_figure(out/'figures',r,labels)
    assert len(ledger)==32 and len({a[0]for a in ledger})==32
    with (out/'figure_files.csv').open('w',encoding='utf8',newline='')as stream:
        wr=csv.writer(stream)
        wr.writerow(['file','bytes','sha256','inspection'])
        wr.writerows(ledger)
    summary=dict(status='PASS',figures=4,widths_mm=[85,170],files=len(ledger),labels=len(labels),
                 clip_or_overlap=0,tables={p.name:sha(p)for p in sorted((out/'tables').glob('*.docx'))},
                 table_rows_checked=count,landmark_grid=[1,2,2],analysis=False)
    (out/'qa.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf8')
    print(json.dumps(summary))
if __name__=='__main__':main()
