"""Build a Chinese review PDF with native vector R figures and source evidence."""
import csv
import io
import json
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph, Table, TableStyle

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'test-output/wgcna'
OUT = ROOT / 'output/pdf'
OUT.mkdir(parents=True, exist_ok=True)
FONT = 'ReviewChinese'
pdfmetrics.registerFont(TTFont(FONT, 'C:/Windows/Fonts/msyh.ttc', subfontIndex=0))
NAVY = colors.HexColor('#16324F')
BLUE = colors.HexColor('#1A6D91')
GREY = colors.HexColor('#526371')
W, H = A4


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


summary = {r['run']: r for r in rows(DATA / 'summary.csv')}
runs = json.loads((DATA / 'runs.json').read_text())
group_keys = [r['key'] for r in runs if r['type'] == 'group']
primary = 'merge_15471_16515_62452'
clinical = 'merge_tumors'


def assoc(key):
    return rows(DATA / key / 'network/wgcna_module_traits.csv')


def significant(key):
    return sorted([r for r in assoc(key) if r['q'] and float(r['q']) < .05], key=lambda r: float(r['q']))


def readable(key):
    if key.startswith('clinical_'): return '单队列 GSE' + key.split('_')[1]
    if key == 'merge_tumors': return '三队列肿瘤临床网络'
    return ' + '.join('GSE' + n for n in key.split('_')[1:])


def fnum(s, decimals=3):
    return f'{float(s):.{decimals}f}' if s not in ('', 'NA') else '-'


def sci(s): return f'{float(s):.2g}' if s else '-'


class Narrative:
    def __init__(self):
        self.buffer = io.BytesIO()
        self.c = canvas.Canvas(self.buffer, pagesize=A4)
        self.y = 0
        self.pages = 0

    def start(self, title, subtitle='TRANSCRIPTOME-KIT / 本地实跑验证 / 2026-10-14'):
        if self.pages: self.c.showPage()
        self.pages += 1
        self.c.setFillColor(NAVY); self.c.rect(0, H-105, W, 105, fill=1, stroke=0)
        self.c.setFillColor(colors.white); self.c.setFont(FONT, 19)
        self.c.drawString(36, H-54, title)
        self.c.setFont(FONT, 9); self.c.drawString(36, H-80, subtitle)
        self.y = H - 132

    def text(self, text, size=10.2, color=GREY, gap=12):
        style = ParagraphStyle('p', fontName=FONT, fontSize=size, leading=size*1.65,
                               textColor=color, wordWrap='CJK')
        p = Paragraph(text, style)
        _, height = p.wrap(W-72, H)
        if self.y-height < 55: raise ValueError(f'Page {self.pages} overflows: {text[:60]}')
        p.drawOn(self.c, 36, self.y-height)
        self.y -= height+gap

    def label(self, text): self.text(text, size=12, color=BLUE, gap=6)

    def table(self, data, widths, size=9, gap=16):
        ps = ParagraphStyle('cell', fontName=FONT, fontSize=size, leading=size*1.45, wordWrap='CJK')
        cells = [[Paragraph(str(cell), ps) for cell in row] for row in data]
        t = Table(cells, colWidths=widths, hAlign='LEFT', repeatRows=1)
        t.setStyle(TableStyle([
            ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#E8F0F4')),
            ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.white, colors.HexColor('#F7F9FA')]),
            ('VALIGN', (0, 0), (-1, -1), 'TOP'),
            ('TOPPADDING', (0, 0), (-1, -1), 7), ('BOTTOMPADDING', (0, 0), (-1, -1), 7),
            ('LINEBELOW', (0, 0), (-1, 0), .6, colors.HexColor('#B8CDD8')),
        ]))
        _, height = t.wrap(W-72, H)
        if self.y-height < 55: raise ValueError(f'Table overflows page {self.pages}')
        t.drawOn(self.c,36,self.y-height);self.y-=height+gap

    def finish(self):
        self.c.save();self.buffer.seek(0);return PdfReader(self.buffer)


doc = Narrative()
doc.start('多队列去批次与 WGCNA 验证')
doc.label('已完成 5 次合并去批次、7 个网络的真实数据验证')
doc.text('使用 GSE15471、GSE16515 和 GSE62452。四种分组组合分别建网；另外对三队列全部肿瘤建临床网络，并以两个原始单队列肿瘤网络作对照。全部分析正常结束，7 个网络的 signed R² 均达到 0.8，未使用手工 power 兜底。')
doc.table([['主分析','样本 / 患者','网络结果'],
           ['三队列肿瘤 / 非肿瘤','214 / 117','8 个非 grey 模块；5 个分组关联 q &lt; 0.05'],
           ['三队列肿瘤临床','141 / 141','14 个非 grey 模块；9 个模块-性状检验 q &lt; 0.05'],
           ['GSE62452 肿瘤对照','69 / 69','11 个模块；6 个临床检验 q &lt; 0.05'],
           ['GSE16515 肿瘤对照','36 / 36','17 个模块；年龄 / 性别未见 BH 显著关联']], [135,95,293])
doc.label('这次验证说明什么')
doc.text('公开数据的下载、探针注释、样本匹配、去批次、模块发现、分组和临床关联可以连通。三队列分组网络中 blue 模块关联最强：partial r = 0.666，BH q = 3.60 × 10^-21。ECT2、HN1、S100A10 是该模块按 |kME| 排序的前三个候选 hub。')
doc.label('确认结果时请保留的解释边界')
doc.text('这些是探索性流程验证结果。多队列分组网络保留了组织分组信号，可能反映组织成分；同一批样本建网并检验关联，尚未做外部验证、模块保留分析或功能富集。不同网络的同色模块不自动对应。临床显著检验中 G2/G3 指标相关，9 个检验不等于 9 个独立发现。')
doc.text('所有修改和产物保留在本地；尚未提交、推送或发布 GitHub。PDF 用于你确认分析口径、图表和后续完善方向。', color=NAVY)

doc.start('数据来源与实际分析集')
doc.table([['队列 / 平台','原始样本','分组网络','肿瘤临床网络'],
           ['GSE15471 / GPL570','78','72：36 肿瘤 + 36 正常','36 肿瘤'],
           ['GSE16515 / GPL570','52','52：36 肿瘤 + 16 正常','36 肿瘤'],
           ['GSE62452 / GPL6244','130','90：45 肿瘤 + 45 邻癌','69 肿瘤']], [150,62,180,131])
doc.text('GSE15471 的 6 个 *_rep 技术重复从分组及临床分析中剔除，保留主芯片。GSE62452 的 E012 / E12 等患者标识统一去除数字前导零；40 个数字标题样本无法可靠还原患者配对，分组网络排除，肿瘤临床网络保留其中的单个肿瘤样本。GSE16515 的一个无患者数字标题肿瘤样本以 GSM 作独立键，配对关系未知。患者键均加队列前缀，跨研究重复患者身份仍需原研究核实。')
doc.label('临床字段按来源使用，缺失值保持缺失')
doc.table([['字段','真实来源 / 有效肿瘤 n','处理'],
           ['年龄、性别','GSE16515：36','年龄连续；Male 指标为 1，Female 为 0'],
           ['分级','GSE62452：68','Gx 为缺失；G2、G3、G4 显式 one-vs-rest'],
           ['分期','GSE62452：68','&gt;IIB 不强行编码；各水平 one-vs-rest'],
           ['随访时间、状态','GSE62452：66','本次不将删失随访时间作 Pearson 性状；留给 KM/Cox']], [100,166,257])
doc.text('统计编码省略首水平；二分类热图同时显示两组，补集 r 取反，P/q/n 相同，仍计一个独立检验。多分类 G3 是对其他已知分级的比较，不是直接对 G1；二分类任一水平少于 5 例时跳过。热图标实际 n；样本审计在 test-output/wgcna/cohorts/sample_audit.csv。',size=9.5)
doc.label('官方数据与校验记录')
for gse in ('GSE15471','GSE16515','GSE62452'):
    url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}'
    doc.text(f'<link href="{url}" color="#1A6D91">{gse} 官方 GEO 页面</link>',size=9,gap=3)
doc.text('表达 series matrix 和含平台注释的 family SOFT 均从 NCBI HTTPS FTP 下载。sources.json 保存 6 个完整下载直链、文件大小及 SHA256；报告对应当前缓存文件。',size=9,gap=0)

doc.start('去批次与网络质量检查')
doc.label('同平台和跨平台组合分别运行')
data=[['组合','n','共同基因','批次解释比例<br/>前 → 后','power / R²','模块 / 显著']]
for key in group_keys+[clinical]:
    s=summary[key]
    short='肿瘤三队列' if key==clinical else '+'.join(key.split('_')[1:])
    data.append([short,s['samples'],s['common_genes'],f"{100*float(s['batch_fraction_before']):.2f}% → {100*float(s['batch_fraction_after']):.3f}%",f"{s['power']} / {fnum(s['signed_R2'])}",f"{s['modules']} / {s['significant_tests']}"])
doc.table(data,[105,32,65,125,96,100],size=8.5)
doc.text('批次解释比例在全部共同基因上计算：控制分组后，加入批次能额外解释的残差平方和占比。临床肿瘤合并无变化分组，用截距模型。该数字与软件日志的 PC1 批次 R² 不是同一指标。下降说明数值上的批次差异减少，不证明所有技术偏差已消失或全部生物差异均被保留。',size=9.6)
doc.label('网络参数与 QC')
doc.text('每次从有效基因中取方差最高的 3000 个，不按差异基因预筛。signed network / signed TOM；Pearson 相关；最小模块 30；合并高度 0.25；最大块 3000；种子 20261014。自动 power 满足 signed R² ≥ 0.8 且平均连接度 ≥ 1。',size=9.8)
doc.table([['网络','power / signed R²','平均连接度','grey 基因'],
           *[[readable(k),f"{summary[k]['power']} / {fnum(summary[k]['signed_R2'])}",fnum(summary[k]['mean_connectivity'],2),summary[k]['grey_genes']] for k in [primary,clinical,'clinical_16515','clinical_62452']]], [214,128,96,85])
doc.text('已检查表达全部有限、去批次前后维度不变、样本顺序与批次表一致、合并临床表与原始标题精确匹配。样本和基因 QC 表、sample tree、阈值曲线与 R 版本记录均保留。未按树状图自动删离群样本。',size=9.5)

doc.start('分组关联与候选 hub')
doc.text('三队列主网络：117 肿瘤、97 非肿瘤，共 214 份组织 / 117 个患者键。控制 dataset，按患者聚类计算 HC1 标准误及 t 检验。下表相对于 tumor=1；热图同时显示 normal 与 tumor，r 互为相反数，P/q/n 相同。BH 在 8 个独立模块检验上校正。')
sizes={r['module']:r['genes'] for r in rows(DATA/primary/'network/wgcna_module_sizes.csv')}
hubs=rows(DATA/primary/'network/wgcna_hub_candidates.csv')
data=[['模块 / 基因数','partial r','BH q','前三候选 hub（|kME|）']]
for a in significant(primary):
    module=a['module'][2:]
    top=[r for r in hubs if r['module']==module][:3]
    text='<br/>'.join(f"{r['gene']} ({float(r['kME']):.3f})" for r in top)
    data.append([f"{module} / {sizes[module]}",fnum(a['r']),sci(a['q']),text])
doc.table(data,[116,65,83,259],size=9)
doc.text('所有候选 hub 按本模块内表达与 eigengene 的绝对相关系数排序，未额外检验组间差异、连接度稳定性或因果作用。其名称只代表本次使用的平台注释；例如 HN1 是注释中的原始 Symbol。')
doc.label('不同组合的结果如何比较')
doc.text('两两组合分别检出 9、6、8 个模块，其中 6、5、6 个分组关联显著；三队列检出 8 个模块，其中 5 个显著。样本数、共同基因、方差筛选及模块边界都会变化；颜色是网络内标签，不能据同色认定跨网络复现。图示以三队列主网络为主，其余组合热图附后。',size=9.6)

doc.start('临床关联与单队列对照')
doc.text('三队列肿瘤网络共 141 个肿瘤样本，临床关联只使用提供字段的原始队列。年龄/性别 n=36；分级/分期 n=68。热图显示 partial r、BH q 和完整样本 n；多个临床字段逐项建模，未互相调整年龄、性别、分期或分级。')
data=[['模块','性状（one-vs-rest）','r','BH q','n']]
for a in significant(clinical): data.append([a['module'][2:],a['trait'],fnum(a['r']),sci(a['q']),a['n']])
doc.table(data,[100,174,64,97,88],size=8.6)
doc.text('年龄/性别在合并临床网络及 GSE16515 单队列肿瘤对照中均未见 q &lt; 0.05。GSE62452 单队列肿瘤网络有 6 个显著模块-性状检验，涉及分级及 stage=III；这支持这些性状值得继续验证，但尚不能把不同网络模块认定为相同或保留。',size=9.6)
doc.text('临床合并使用无协变量 ComBat：年龄、性别或分级可能受缩放影响，且字段只存在于一个队列，不能解释为跨队列临床证据。上游当前仅支持保护 group，已通过单队列未做 ComBat 的对照降低这一解释风险；正式临床结论仍建议优先在单队列分析，再做外部验证。',size=9.6,color=NAVY)

doc.start('修复记录与复现方式')
doc.table([['问题 / 影响','修复与验证'],
           ['Windows 反斜杠绝对路径<br/>包装器找错公共库','7 个包装器统一路径分隔符；从其他工作目录实际启动回归通过。'],
           ['--inputs 多路径转换不完整<br/>第二个矩阵传入错误路径','把 inputs 纳入列表路径转换；真实 Bash 参数检查通过。'],
           ['默认 PCA t 椭圆缺 MASS<br/>ComBat 完成后整流程崩溃','缺包时提示并跳过椭圆，保留散点和分析结果；5 次真实合并成功。'],
           ['空白分组被当作有效水平','trim 后将空串作为缺失；drop 模式实测正确剔除 2 个样本。'],
           ['重复表达/分组/临床键<br/>改名或取第一条可能错配','表达样本冲突及分组、批次、临床重复键直接报错；要求表达和元数据一致加前缀。'],
           ['WGCNA 接口缺失','新增建网、显式性状编码、实际 n、聚类推断、BH、grey 排除和 PDF 输出。'],
           ['组织关联热图只显示 tumor','补齐 normal/tumor 两列；补集 r 取反，共享 P/q/n；不重复 BH 或显著模块计数。']], [216,307],size=9)
doc.label('可复跑的代码与记录')
doc.text('validation/download_wgcna_cohorts.py 保存数据来源；用 01_geo_normalize.R 逐队列注释标准化；validation/prepare_wgcna_cohorts.py 留样本审计；validation/run_wgcna_validation.py 运行 5 次合并与 7 个网络；validation/summarize_wgcna.R 核验匹配和质量；本脚本组装 PDF。',size=9.5)
doc.text('回归：tests/test_r_wrappers.py（2 项入口测试，涵盖 7 个包装器）；tests/test_merge_validation.R（空白分组和重复键）；tests/test_wgcna_boundaries.R（样本乱序、缺失、分类编码、混杂及聚类推断）；GEO 数据引导既有 6 项测试。完整命令、参数、RDS、CSV、日志和 sessionInfo 在本地验证目录保存。',size=9.5)
doc.text('下面是保留矢量质量的原始图：4 组去批次前后 PCA、主网络阈值和模块图、所有分组与临床热图，以及主网络样本树。图中的 NA 表示缺失、稀疏或无法估计的性状检验；不是 r=0。',size=9.5)

writer=PdfWriter()
for page in doc.finish().pages: writer.add_page(page)


def figure_page(title, caption, panels):
    width,height=landscape(A4)
    page=writer.add_blank_page(width=width,height=height)
    count=len(panels)
    gap=16
    panel_w=(width-56-gap*(count-1))/count
    for i,path in enumerate(panels):
        source=PdfReader(path).pages[0]
        sw,sh=float(source.mediabox.width),float(source.mediabox.height)
        available_h=height-128
        scale=min(panel_w/sw,available_h/sh)
        tx=28+i*(panel_w+gap)+(panel_w-sw*scale)/2
        ty=57+(available_h-sh*scale)/2
        page.merge_transformed_page(source,Transformation().scale(scale).translate(tx,ty))
    overlay=io.BytesIO();c=canvas.Canvas(overlay,pagesize=(width,height))
    c.setFont(FONT,16);c.setFillColor(NAVY);c.drawString(28,height-32,title)
    ps=ParagraphStyle('caption',fontName=FONT,fontSize=9,leading=13,wordWrap='CJK',textColor=GREY)
    p=Paragraph(caption,ps);_,ph=p.wrap(width-56,100);p.drawOn(c,28,height-47-ph)
    c.save();overlay.seek(0);page.merge_page(PdfReader(overlay).pages[0])


for key in group_keys:
    s=summary[key]
    figure_page('去批次 QC / '+readable(key),
                f"左：校正前；右：ComBat 校正后。n={s['samples']}，控制 group。颜色表示来源队列；缺少 MASS 时省略 t 椭圆。",
                [DATA/key/'merged_pca_before.pdf',DATA/key/'merged_pca_after.pdf'])
figure_page('主分组网络 / 软阈值选择','3000 个高方差基因；signed network。自动选择 power=18，signed R²=0.802，平均连接度=17.90。',
            [DATA/primary/'network/wgcna_soft_threshold.pdf'])
figure_page('主分组网络 / 共表达模块','三队列 214 份组织，8 个非 grey 模块；grey 为未分配基因。颜色只标识当前网络内模块。',
            [DATA/primary/'network/wgcna_modules.pdf'])
figure_page('主分组网络 / 组织分组关联','两列同时显示 normal、tumor。控制 dataset，患者聚类 HC1 推断；r 互为相反数，BH q 与 n 相同，每模块仍计一个独立检验。',
            [DATA/primary/'network/wgcna_module_traits.pdf'])
for key in group_keys:
    if key==primary:continue
    figure_page('分组组合 / '+readable(key),'同时展示 normal/tumor：partial r 正负相反，BH q 与 n 相同；仍计一个独立检验。各组合独立建网，颜色没有预设对应关系。',
                [DATA/key/'network/wgcna_module_traits.pdf'])
figure_page('临床肿瘤网络 / 模块与阈值','141 个肿瘤；power=14，signed R²=0.843；14 个非 grey 模块。临床字段按原队列可用样本检验。',
            [DATA/clinical/'network/wgcna_soft_threshold.pdf',DATA/clinical/'network/wgcna_modules.pdf'])
figure_page('临床肿瘤网络 / 性状关联','年龄/性别 n=36，分级/分期 n=68。NA 格为缺失或少于 5 例的分类水平，未计算 P 值；分类为 one-vs-rest。',
            [DATA/clinical/'network/wgcna_module_traits.pdf'])
for key in ('clinical_16515','clinical_62452'):
    figure_page('原始单队列肿瘤对照 / '+readable(key),'直接使用原队列标准化肿瘤表达，未做跨队列 ComBat。图中不可用临床字段保持 NA。',
                [DATA/key/'network/wgcna_module_traits.pdf'])
figure_page('样本树 / 主分组与临床网络','左：214 份组织的主分组网络；右：141 个肿瘤的临床网络。按完整表达距离聚类，未自动剔除离群样本。',
            [DATA/primary/'network/wgcna_sample_tree.pdf',DATA/clinical/'network/wgcna_sample_tree.pdf'])

# Page numbers are applied after assembly, including all original vector figures.
total=len(writer.pages)
for i,page in enumerate(writer.pages,1):
    width,height=float(page.mediabox.width),float(page.mediabox.height)
    overlay=io.BytesIO();c=canvas.Canvas(overlay,pagesize=(width,height))
    c.setFillColor(GREY);c.setFont(FONT,8)
    c.drawString(28,22,'transcriptome-kit · 本地验证 · 待用户确认')
    c.drawRightString(width-28,22,f'{i} / {total}')
    c.save();overlay.seek(0);page.merge_page(PdfReader(overlay).pages[0])
writer.add_metadata({'/Title':'多队列去批次与 WGCNA 验证','/Author':'transcriptome-kit','/Subject':'真实 GEO 数据 / 本地待确认'})
target=OUT/'wgcna_validation_review.pdf'
with target.open('wb') as handle: writer.write(handle)
reader=PdfReader(target)
assert len(reader.pages)==total and total>=15
assert all((page.extract_text() or '').strip() for page in reader.pages)
print(target, total, 'pages',target.stat().st_size,'bytes')
