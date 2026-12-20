from docx import Document
from docx.shared import Cm,Pt,RGBColor
from docx.oxml import OxmlElement as O
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH as PA
import re
doc=Document()
sec=doc.sections[0]
sec.page_height=Cm(29.7);sec.page_width=Cm(21)
sec.left_margin=sec.right_margin=Cm(2.1)
sec.top_margin=Cm(2.05);sec.bottom_margin=Cm(1.92)
sec.header_distance=Cm(1);sec.footer_distance=Cm(1)
def stylefont(s,size,bold=False,col='192B37',cn='微软雅黑',en='Calibri'):
 s.font.name=en;s.font.size=Pt(size);s.font.bold=bold;s.font.color.rgb=RGBColor.from_string(col)
 prop=s._element.get_or_add_rPr()
 fonts=prop.rFonts
 for a in list(fonts.attrib):
  if 'theme' in a.lower():del fonts.attrib[a]
 fonts.set(qn('w:eastAsia'),cn)
for name,size in [('Normal',10.7),('Title',21),('Heading 1',18),('Heading 2',13)]:
 st=doc.styles[name];stylefont(st,size,name!='Normal','000000' if name!='Normal' else '172939')
 pf=st.paragraph_format;pf.space_before=Pt(7 if name=='Heading 2' else 0);pf.space_after=Pt(6 if name=='Normal' else 8);pf.line_spacing=Pt(18.5 if name=='Normal' else size*1.5)
 for obj in st.element.xpath('./w:pPr/w:pBdr'):obj.getparent().remove(obj)
def run(p,s,size=10.7,b=False,col='172939',en='Calibri'):
 r=p.add_run(s);stylefont(r,size,b,col,en=en);return r
def p(s,small=False):
 a=doc.add_paragraph()
 for j,part in enumerate(s.split('**')):run(a,part,9.4 if small else 10.7,j%2==1,'415C6E' if small else '172939')
 if small:a.paragraph_format.line_spacing=Pt(16)
 return a
def h(s):doc.add_heading(s,2)
def page(s):
 a=doc.add_heading(s,1);a.paragraph_format.page_break_before=True
def eq(s):
 a=doc.add_paragraph();a.paragraph_format.space_after=Pt(4);a.paragraph_format.left_indent=Cm(.38);a.paragraph_format.line_spacing=Pt(19)
 for f in re.split(r'([_^]\{[^}]+\})',s):
  if f.startswith(('_','^')):
   r=run(a,f[2:-1],11.7,False,'124A65','Cambria Math')
   if f[0]=='_':r.font.subscript=True
   else:r.font.superscript=True
  else:run(a,f,11.7,False,'124A65','Cambria Math')
def table(head,rows,widths,align=[],size=10):
 t=doc.add_table(rows=0,cols=len(head));t.autofit=False;t.alignment=WD_TABLE_ALIGNMENT.CENTER
 for c,w in zip(t.columns,widths):c.width=Cm(w)
 bd=O('w:tblBorders')
 for b in ('top','left','bottom','right','insideH','insideV'):
  el=O('w:'+b)
  for k,v in [('val','single'),('sz','5'),('color','D9D9D9')]:el.set(qn('w:'+k),v)
  bd.append(el)
 t._tbl.tblPr.append(bd)
 for i,row in enumerate([head]+rows):
  rr=t.add_row()
  for j,(c,s,w) in enumerate(zip(rr.cells,row,widths)):
   c.width=Cm(w);c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
   bg=O('w:shd');bg.set(qn('w:fill'),'204763' if i==0 else ('FFFFFF' if i%2 else 'F0F5F8'));c._tc.get_or_add_tcPr().append(bg)
   a=c.paragraphs[0];a.alignment=PA.LEFT if j in align else PA.CENTER
   a.paragraph_format.space_before=a.paragraph_format.space_after=Pt(4.5);a.paragraph_format.line_spacing=Pt(15)
   run(a,s,size,i==0,'FFFFFF' if not i else '172939')
 a=doc.add_paragraph();a.paragraph_format.line_spacing=Pt(6);a.paragraph_format.space_after=Pt(0)
def link(a,txt,url):
 el=O('w:hyperlink');el.set(qn('r:id'),a.part.relate_to(url,RT.HYPERLINK,is_external=True))
 r=run(a,txt,10,False,'145877');r.underline=True;el.append(r._r);a._p.append(el)
hdr=sec.header.paragraphs[0]
run(hdr,'电力电子与微电网     /     小信号稳定性研究方案',9,False,'000000')
foot=sec.footer.paragraphs[0];foot.alignment=PA.RIGHT;run(foot,'孤岛光储微电网     /     ',9,False,'465F70')
field=O('w:fldSimple');field.set(qn('w:instr'),'PAGE');foot._p.append(field)
doc.add_paragraph('孤岛光储微电网小信号稳定性研究方案','Title')
p('本研究考察两个问题。固定负荷和设备容量后，提高跟网型光伏的有功出力占比，会怎样改变系统振荡模态？在同一中等占比下，调整构网型储能的虚拟阻尼，能否加快母线频率振荡的衰减？')
p('**算例结论**　五个工作点的特征值实部均为负。光伏占比从 20% 升到 80% 时，主导模态阻尼比约为 0.375，几乎不变。固定 50% 占比，虚拟阻尼从 8 增至 16 后，该模态的阻尼比由约 0.25 增至 0.50。以上来自平衡点和雅可比矩阵计算，阶跃响应尚待时域验证。')
h('文献依据与建模取舍')
p('**孤岛系统如何建模**　Pogaku 等将逆变器、网络与负荷变换到同一参考系，在工作点线性化并通过实验检验模态 [1]。Gao 等进一步研究两类逆变器共存的孤岛系统 [2]。因此，本研究统一电气量的参考系，同时保留跟网控制器与构网电势之间的相对角。')
p('**构网储能如何承担功率差额**　D’Arco 等用虚拟摆动方程确定变流器的相位，并在孤岛下研究参数灵敏度 [3]。考虑到一次调节可以留下稳态频差，本算例借鉴二次调频的积分恢复原理 [4]，在单台储能中加入频率积分反馈，让三档出力都回到 50 Hz。')
p('**为何保留锁相环**　Musengimana 等描述了光伏逆变器的同步旋转坐标系锁相环及其电流控制 [5]。尚佳宇等表明，孤岛并联运行时，构网功率环与跟网锁相环可通过基波频率变化相互作用 [6]。据此，光伏电流方向由锁相环动态决定，弱电网算例的稳定边界不直接移用。')
p('**如何安排光储试验**　Roozbehani 等以构网电池和跟网光伏组成混合微电网，并研究孤岛负荷变化 [7]。为单独识别光伏出力的影响，本方案关闭光伏附加调频，在可用功率充足时直接设置有功指令。')
h('对照试验安排')
table(['试验','比较工况','试验设置','主要观测量'],[
['光伏出力','L、M、H','光伏有功指令 16、40、64 kW','主导根及锁相环模态'],
['虚拟阻尼','M−、M、M+','储能阻尼系数 8、12、16','同一低频模态的阻尼比'],
['阶跃验证','M−、M、M+','各施加相同的 0.8 kW 阶跃','母线频率与衰减包络']
],[2.5,3.25,6.05,5.0],[2,3],9.6)
h('研究边界')
p('研究对象为三相平衡、无外部电网支撑的单母线微电网。储能与光伏各一台，负荷采用有限响应速度的恒功率模型。研究针对已同步、未限流的局部运行状态。下文参数均为自设算例，未拟合具体设备，结论不用于判定故障穿越、黑启动或最大安全接入容量。')
page('1  逆变器平均值模型')
p('在构网电势的同步旋转坐标系内，用复数 d + jq 表示标幺空间矢量。v 为公共交流母线（PCC）电压，g 为储能支路注入电流，l 为负荷吸收电流，i 为光伏在自身锁相坐标系中的电流。复功率 S = v·conj(I)，正无功负荷为感性。时间单位为秒。')
table(['参数组','取值','物理含义'],[
['基值','100 kVA，400 V，50 Hz','三相容量、线电压有效值、频率。电流基值为 144.34 A'],
['电气网络','R = 0.02，X = 0.08，B = 0.04','储能串联电阻、电抗与母线并联电容电纳，均为标幺值'],
['储能控制','E = 1.02，P₀ = 0.40，H = 2 s','电势幅值、有功偏置与惯性常数。基准 D = 12，Kᵢ = 64 s⁻¹'],
['光伏同步','ωₙ = 2π × 12 rad/s，ζₙ = 0.707','归一化锁相环设计参数。电流环等效时间常数 2 ms'],
['负荷','80 kW，20 kvar，τₗ = 5 ms','稳态恒有功、恒无功，电流按一阶环节跟踪目标']
],[2.7,6.25,7.85],[1,2],9.6)
h('构网型储能与母线')
p('以受控电压源 E 等效开关周期平均后的储能桥臂和快速内环。记 s 为标幺频差，a 为二次调频功率修正量，ω₀ = 2π × 50，Ω 为构网角速度。Pₑ 在串联支路送端测量，含电阻损耗。')
eq('Ω = ω₀(1 + s)      Pₑ = E Re(g)      2H ds/dt = P₀ + a − Pₑ − Ds      da/dt = −Kᵢ s')
eq('dg/dt = (ω₀/X)(E − v − Rg) − jΩg       dv/dt = (ω₀/B)(g + i e^{jδ} − l) − jΩv')
eq('τₗ dl/dt = (P_{L} − jQ_{L}) / conj(v) − l')
p('D 表示单位标幺频差对应的阻尼功率。若频率下降，−Ds 立即增加功率指令，a 随后累积以补足持续缺额。电压源自主生成相位，母线电压还受支路压降影响。')
h('跟网型光伏与锁相环')
p('令 δ 为锁相角减构网角，ξ 为锁相环积分输出。用母线电压幅值归一化 q 轴误差，取 Kₚ = 2ζₙωₙ、Kₗ = ωₙ²。光伏用 d 轴电流跟踪有功，q 轴电流指令为零。')
eq('ε = Im(v e^{−jδ}) / |v|       dδ/dt = Kₚ ε + ξ − ω₀s       dξ/dt = Kₗ ε')
eq('τᵢ di/dt = P_{PV}^{*} / |v| − i       I_{PV} = i e^{jδ}')
p('锁定后 ε = 0 且 d 轴正向对齐母线电压，光伏稳态无功为零。相位暂时失配时，注入电流会改变母线电压，再反馈至锁相环。模型忽略开关纹波、直流侧、光伏滤波损耗及限流。',True)
page('2  基准工作点与功率核对')
p('定义光伏出力占比 ρ = P_{PV} / P_{L}，两项均按母线实测的稳态有功计算。两台逆变器额定容量各 100 kVA，假设光伏可用交流功率至少 64 kW，储能在试验时段具备足够能量。基准点 M 取 ρ = 50%。各档只改光伏指令，储能有功随调频积分状态自动调整。'.replace('P_{PV} / P_{L}','光伏有功 / 负荷有功'))
h('求解高电压支路')
p('暂以母线电压为实轴，记 U = |v|。由电流平衡求储能电流 G，再由串联压降求电势相量 F。在 0.85 至 1.15 pu 内求 |F| = E 的根，随后转回构网坐标系。')
eq('G = (P_{L} − P_{PV}^{*} − jQ_{L}) / U + jBU       F = U + (R + jX)G       δ = −arg(F)')
eq('v = U e^{jδ}       g = G e^{jδ}       i = P_{PV}^{*} / U       s = ξ = 0       a = E Re(g) − P₀')
table(['工况','占比','光伏\nkW','储能母线侧\nkW / kvar','储能送端\nkW','铜耗\nkW','线电压\nV','储能 / 光伏\n电流 A'],[
['L','20%','16','64 / 16.056','64.883','0.883','397.21','95.91 / 23.26'],
['M','50%','40','40 / 16.010','40.372','0.372','399.50','62.27 / 57.81'],
['H','80%','64','16 / 15.968','16.101','0.101','401.62','32.50 / 92.00']
],[1.25,1.3,1.5,2.95,2.25,1.75,2.0,3.8],size=9.6)
p('**基准点 M**　母线电压 v = 0.998359 − j0.028233 pu，δ = −1.620°，a = 0.003722 pu。送端有功与光伏有功之和为 40.372 + 40 = 80 + 0.372 kW。无功平衡为储能送端 17.499 加电容补偿 3.990，等于负荷 20 加电感吸收 1.489 kvar。')
p('三档的电压均在自定的 0.95 至 1.05 pu 内，两台设备电流均低于 144.34 A。未舍入数据的有功、无功残差绝对值分别小于 10⁻⁶ W、10⁻⁶ var。')
h('稳态基波核对')
a=doc.add_paragraph();a.paragraph_format.line_spacing=1.;a.alignment=PA.CENTER
a.add_run().add_picture('microgrid/results/steady_currents.png',width=Cm(16.35))
p('图 1　三档工作点的 A 相电流。蓝实线为储能，橙虚线为光伏，灰点线为负荷。图中正弦波由稳态相量解析重构，电容电流未画出。储能在高光伏出力下仍承担大部分负荷无功。',True)
p('每档按 50 Hz 重构 10 周期，三相相差 120°，核算三相瞬时有功之和为 80 kW。此检查验证相量、相序和功率换算。动态收敛性需另用扰动响应检验。')
page('3  线性化与模态比较')
p('保留 12 个实状态，顺序为 s、a、储能电流 dq、母线电压 dq、负荷电流 dq、δ、ξ 和光伏电流 dq。以构网角为参考，只保留相对角，消除全系统同时旋转引起的自由度。对每个平衡点单独计算状态矩阵 A = ∂F/∂x，其中 F 为状态方程右端。')
eq('λ = σ ± jω       f_{osc} = |ω| / (2π)       ζ = −σ / √(σ² + ω²)       α = max Re(λ)')
p('以实部最大者判定主导模态。α < 0 表示该模型在工作点附近渐近稳定。仅对复根报告振荡频率和阻尼比。中心差分步长从 10⁻⁵ 减至 5 × 10⁻⁶ 后，匹配特征值最大变化小于 4 × 10⁻⁸ s⁻¹。')
h('主导特征值与虚拟阻尼')
table(['工况','占比','D','主导特征值  s⁻¹','频率  Hz','阻尼比 ζ','衰减常数  s'],[
['L','20%','12','−1.50002 ± j3.70814','0.59017','0.37500','0.667'],
['M','50%','12','−1.50003 ± j3.70819','0.59018','0.37500','0.667'],
['H','80%','12','−1.50005 ± j3.70823','0.59018','0.37500','0.667'],
['M−','50%','8','−1.00001 ± j3.87307','0.61642','0.25000','1.000'],
['M+','50%','16','−2.00006 ± j3.46418','0.55134','0.50000','0.500']
],[1.45,1.45,1.,5.0,2.35,2.4,3.15],size=9.9)
p('衰减时间常数取 −1/σ。M−、M、M+ 共用同一个稳态，因为 s = 0 时阻尼项消失。慢模态主要由频差 s 和积分功率 a 决定，二者归一化参与因子各约 0.50。忽略快速电气反馈后，特征方程近似为 2Hλ² + Dλ + Kᵢ = 0，故 ζ ≈ D / (2√(2HKᵢ)) = D / 32。')
h('出力变化对其他模态的影响')
table(['模态与指标','L','M','H'],[
['锁相环模态频率 / Hz','8.508','8.539','8.568'],
['锁相环模态阻尼比','0.70605','0.70441','0.70252'],
['最小阻尼比对应频率 / Hz','938.92','942.54','947.29'],
['全谱最小振荡阻尼比','0.00701','0.00740','0.00792']
],[7.2,3.2,3.2,3.2],[0])
p('光伏占比升高时，锁相环模态阻尼略降，最小振荡阻尼比却略升。M 点约 943 Hz 的模态实部为 −43.85 s⁻¹，包络约 23 ms 降至初值的 1/e，远快于主导频率模态。该频段对被省略的内环、延迟和寄生阻尼敏感，不能据此判断实机高频稳定裕度。')
p('每个工作点有四对复根和四个实根。完整根谱、各状态参与因子和负荷至频率的阶跃模态系数见 modes.csv。',True)
page('4  母线频率阶跃验证方案')
p('**验证目的**　检验线性模型预测的振荡频率与衰减速率。选择 M−、M、M+ 三组，三者的初始电压、功率分配和锁相状态完全相同，可隔离虚拟阻尼的作用。三档光伏占比的慢模态差异极小，单靠数秒的频率波形难以辨认。')
h('统一扰动与采样')
table(['项目','预定设置'],[
['初始条件','由各工况的 12 个平衡状态初始化。阶跃前保持 1 s，核对母线电压、三相电流、频率与锁相误差。'],
['阶跃指令','在 1 s 时，负荷有功指令从 80 增至 80.8 kW，保持至 9 s。无功仍为 20 kvar，光伏给定保持 40 kW。实际功率经过负荷电流环建立。'],
['计算与记录','采用隐式 Radau 积分，最大步长及输出间隔均为 50 μs。记录母线、构网和锁相频率，以及电压、电流、功率和锁相误差。'],
['复核试验','分别将最大步长减至 25 μs、负荷增量减至 0.4 kW。对照归一化响应，检查数值收敛与小扰动近似。']
],[3.2,13.6],[0,1])
h('测量母线频率')
p('母线电压绝对相角等于构网角加 arg(v)。用状态方程给出的电压导数计算频率，避免直接差分相角时出现跳变。锁相环输出另存，用于判断估计误差。')
eq('f_{PCC} = 50(1 + s) + Im[(dv/dt) / v] / (2π)       f_{PLL} = 50 + (Kₚ ε + ξ) / (2π)')
p('先看阶跃后 100 ms 内的快速变化，再比较 1.2 至 7 s 的低频衰减。固定横纵坐标并叠加三条曲线。频率偏差统一相对于 50 Hz 计算，不能用最初尖峰的大小代替阻尼比。')
h('拟合与验收')
p('在 1.25 至 5 s 窗口拟合下式，令 u = t − 1。由拟合的 σ 和 ω 复算阻尼比，同时记录拟合均方根误差。即使后续波峰过小，也可利用窗口内全部有效样本。')
eq('Δf(u) = c + e^{σu} [A cos(ωu) + B₁ sin(ωu)]')
p('**预期顺序**　同一扰动下，M+ 的慢模态包络衰减最快，M 次之，M− 最慢。依据表中实部，经过 1 s 后各自包络约剩 13.5%、22.3%、36.8%。这些是线性预测值。')
p('建议将频率相对误差 ≤ 5%、阻尼比绝对误差 ≤ 0.03 且衰减排序一致作为本算例验收条件。若超差，先复查窗口和测点，再核对步长、阶跃大小与限流。若多模态叠加明显，改用多模态拟合并保留未通过记录。',True)
page('5  参考文献与复算说明')
refs=[
('N. Pogaku, M. Prodanović, T. C. Green. Modeling, Analysis and Testing of Autonomous Operation of an Inverter-Based Microgrid. IEEE Transactions on Power Electronics, 2007, 22(2), 613–625.','10.1109/TPEL.2006.890003'),
('Y. Gao, H. Ye, J. Yang. Small-Signal Stability Analysis of Islanded Microgrid with Grid-Forming and Grid-Following Inverter-Based Resources. International Conference on Power System Technology (PowerCon), 2023.','10.1109/PowerCon58120.2023.10330931'),
('S. D’Arco, J. A. Suul, O. B. Fosso. Small-signal modeling and parametric sensitivity of a virtual synchronous machine in islanded operation. International Journal of Electrical Power & Energy Systems, 2015, 72, 3–15.','10.1016/j.ijepes.2015.02.005'),
('J. W. Simpson-Porco, Q. Shafiee, F. Dörfler, et al. Secondary Frequency and Voltage Control of Islanded Microgrids via Distributed Averaging. IEEE Transactions on Industrial Electronics, 2015, 62(11), 7025–7038.','10.1109/TIE.2015.2436879'),
('A. Musengimana, H. Li, X. Zheng, Y. Yu. Small-Signal Model and Stability Control for Grid-Connected PV Inverter to a Weak Grid. Energies, 2021, 14(13), 3907.','10.3390/en14133907'),
('尚佳宇，虞家骏，刘增，王施珂，李嘉瑞，刘进军．构网型与跟网型逆变器并联系统精确频域建模及简化稳定判据．电力系统自动化，2025，49(2)，53–63．','https://cnki.istiz.org.cn/kcms/detail/detail.aspx?dbcode=CJFQ&dbname=CJFD2025&filename=DLXT202502005'),
('S. Roozbehani, M. Savaghebi, L. A. De Souza Ribeiro. Grid Services with Grid-Following and Grid-Forming Inverters in Hybrid Photovoltaic-Battery Microgrids. IEEE 53rd Photovoltaic Specialists Conference (PVSC), 2025.','10.1109/PVSC59419.2025.11132517')]
for i,(txt,url) in enumerate(refs,1):
 a=doc.add_paragraph();a.paragraph_format.line_spacing=Pt(15.2);a.paragraph_format.space_after=Pt(7);a.paragraph_format.left_indent=Cm(.72);a.paragraph_format.first_line_indent=Cm(-.72)
 run(a,f'[{i}]   ',10.6,True);run(a,txt+'  ',10.4)
 link(a,'期刊题录' if url.startswith('https') else url,url if url.startswith('https') else 'https://doi.org/'+url)
h('文件及完成状态')
table(['文件','内容','状态'],[
['model.py 及 analyze.py','平均值模型、工作点、矩阵、全谱和参与因子','已计算'],
['steady.py','三档相量重构、三相功率检查与稳态图','已核对'],
['verify_step.py','非线性模型负荷阶跃、波形导出与衰减拟合','脚本已提供，未运行']
],[5.0,7.7,4.1],[0,1],9.5)
p('复算包中 results 目录保存 points.csv、states.csv、modes.csv、五组矩阵及稳态采样值。直接运行 analyze.py 与 steady.py 即可复算。代码以 M- 表示文中的 M−。')
p('后续开展仿真时，应补交母线频率原始数据、统一坐标的验证波形、拟合误差表及步长与扰动减半的复核结果。当前未产生阶跃验证数据。',True)
doc.save('孤岛光储微电网小信号稳定性研究方案.docx')
