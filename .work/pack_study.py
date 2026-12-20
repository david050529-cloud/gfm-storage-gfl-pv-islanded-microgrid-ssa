from pathlib import Path
from docx import Document
from docx.text.paragraph import Paragraph
from docx.table import Table
from docx.oxml.ns import qn
import zipfile,re
base=Path('IslandStudy')
doc=Document(base/'小信号稳定性研究报告.docx')
fig=iter(['steady','scan','poles','step','check'])
md=[]
for child in doc.element.body:
    if child.tag==qn('w:tbl'):
        rows=[[c.text.replace('\n',' ') for c in r.cells] for r in Table(child,doc).rows]
        rows.insert(1,['---']*len(rows[0]))
        md.append('\n'.join('| '+' | '.join(r)+' |' for r in rows))
    if child.tag!=qn('w:p'):continue
    p=Paragraph(child,doc)
    if child.xpath('.//w:drawing'):
        key=next(fig)
        md.append('![研究图表 '+key+'](figures/'+key+'.png)')
        continue
    style=p.style.name
    text=''
    for item in p.iter_inner_content():
        t=item.text
        if not t: continue
        if hasattr(item,'address'):t='['+t+']('+item.address+')'
        elif item.font.subscript:t='<sub>'+t+'</sub>'
        elif item.font.superscript:t='<sup>'+t+'</sup>'
        elif item.bold and style=='Normal':t='**'+t.strip()+'** '
        text+=t
    text=text.strip()
    if text:md.append({'Title':'# ','Heading 1':'## ','Heading 2':'### '}.get(style,'')+text.replace('\n',''))
report='\n\n'.join(md)+'\n'
(base/'小信号稳定性研究报告.md').write_text(report,encoding='utf8')
assert report.count('![')==5 and report.count('](https://')==7
for n in base.glob('*.md'):
    for l in re.findall(r'\]\(([^)]+)\)',n.read_text('utf8')):
        if not l.startswith('http'):assert (base/l).exists(),l
path=Path('毕业设计任务书与研究成果.zip')
with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
    for p in sorted(base.rglob('*')):
        if not p.is_file() or '__pycache__' in p.parts or any(x.startswith('wave_') for x in p.parts):continue
        z.write(p,compress_type=zipfile.ZIP_STORED if p.suffix in ['.png','.docx','.npz'] else zipfile.ZIP_DEFLATED)
with zipfile.ZipFile(path) as z:
    print(path.stat().st_size,len(z.namelist()))
    assert z.testzip() is None
    for n in z.namelist():
        if n.endswith(('.py','.npz','.csv')) and ('/python/' in n or '/tables/' in n):
            assert '..' not in n and n.startswith('IslandStudy/')
            z.extract(n,'.work/package_check')
