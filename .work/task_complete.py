from docx import Document
from docx.shared import Pt
from pathlib import Path
d=Document(Path('D:/浏览器/含构网型储能与跟网型光伏的孤岛微电网小信号稳定性研究.docx'))
p=d.paragraphs
parts=['第1至2周　研读构网、跟网及孤岛稳定性文献，确定双机拓扑、控制结构及参数。','第3至6周　建立十二阶平均值模型，校核20%、50%、80%三档光伏出力的功率平衡与稳态波形。','第7至10周　逐点线性化，计算全谱、主导特征值、振荡频率、阻尼比及参与因子。','第11至14周　比较光伏占比与虚拟阻尼的影响，开展同一负荷阶跃试验，核对频率衰减趋势。','第15至16周　整理工作点、特征值、验证波形和仿真文件，撰写并修改论文。']
for k,t in enumerate(parts,16):
 p[k].runs[1].text='  '+t
 for r in p[k].runs[2:-1]: r.text=''
p[21].runs[3].text='第17周　论文评阅、修改及答辩'
for i in [4,5,6,7,8,9,10]:p[21].runs[i].text=''
p[21].runs[4].text='   '
notes=['  统一采用100 kVA、400 V、50 Hz基值，原负荷为80 kW及20 kvar。','中等光伏占比下，虚拟阻尼系数分别取8、12、16。','选取M、H、M−三组，在1 s时增加0.8 kW有功负荷，以母线频率核验。']
for k,txt in enumerate(notes,23):
 p[k].runs[-1].text=txt
for i in range(5,15):
 if i!=7:p[i].paragraph_format.line_spacing=Pt(21)
p[8].paragraph_format.page_break_before=True
p[15].paragraph_format.page_break_before=False
for i in range(8,15):
 p[i].paragraph_format.line_spacing=Pt(18)
 for r in p[i].runs:
  if r.text.isspace():r.text=''
for i in range(15,29):p[i].paragraph_format.line_spacing=Pt(18)
for i in range(8,29):
 for r in p[i].runs:r.font.size=Pt(10.5)
d.save('IslandStudy/毕业设计任务书（研究内容细化版）.docx')
src=next(Path('.').glob('*（任务书）.md')).read_text(encoding='utf8')
lines=src.splitlines()
for n,line in enumerate(lines):
 if line.startswith('| 第'): 
  j='一二三四五'.index(line[3]); cols=line.split('|');cols[2]=' '+parts[j]+' ';lines[n]='|'.join(cols)
 if line.startswith('| 评阅及答辩'):lines[n]='| 评阅及答辩 | 第17周　论文评阅、修改及答辩 | （1 周） |'
txt='\n'.join(lines)
txt=txt.split('**备注**')[0]+'**备注**\n\n'+'\n\n'.join(n.strip() for n in notes)+'\n\n**指导教师：**'+txt.split('**指导教师：**')[1]
Path('IslandStudy/毕业设计任务书（研究内容细化版）.md').write_text(txt,encoding='utf8')
