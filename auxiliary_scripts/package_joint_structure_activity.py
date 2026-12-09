"""Write the Chinese joint-evaluation report and offline reproducibility archive."""
from pathlib import Path
import csv
import hashlib
import json
import zipfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs/joint_structure_activity_evaluation_20260905'


def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(p, rows):
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def pct(s):
    return f'{float(s)*100:.2f}%'


def link(name, path):
    return f'[{name}]({path.as_posix()})'


def table(rows):
    s = '| 分组 | Gold化合物 N | 有结构及活性的预测 M | 完全正确 T | 待裁决 U | Precision下界 | Recall下界 | F1下界 |\n|---|---:|---:|---:|---:|---:|---:|---:|\n'
    for r in rows:
        s += '| ' + ' | '.join([r['name'], r['evaluation_gold_compounds'], r['submitted_triplets'], r['confirmed_complete'], r['potential_complete'], *[pct(r[k]) for k in ['joint_precision_lower', 'joint_recall_lower', 'joint_f1_lower']]]) + ' |\n'
    return s


def main():
    allfull = read(OUT / 'full_gold_summary_metrics.csv')
    full = [r for r in allfull if r['equivalence'] == 'stereo_sensitive']
    overall = next(r for r in full if r['level'] == 'overall')
    conn = next(r for r in allfull if r['level'] == 'overall' and r['equivalence'] == 'connectivity_only')
    paired = next(r for r in read(OUT / 'summary_metrics.csv') if r['level'] == 'overall' and r['equivalence'] == 'stereo_sensitive')
    detail = [r for r in read(OUT / 'compound_joint_audit.csv') if r['equivalence'] == 'stereo_sensitive']
    pending = [r for r in detail if r['full_potential_joint_correct'] == '1']
    write(OUT / 'needs_adjudication.csv', pending)
    mainrows = []
    for r in full:
        mainrows.append({'统计层面': r['level'], '类别': r['name'], '扫描篇数': r['articles_scanned'], '有效分母篇数': r['articles_evaluable'],
                         'Gold化合物数_N': int(r['evaluation_gold_compounds']), '有结构及活性输出数_M': int(r['submitted_triplets']), '已完全正确数_T': int(r['confirmed_complete']),
                         '待裁决数_U': int(r['potential_complete']), 'Precision_已证实下界': float(r['joint_precision_lower']),
                         'Recall_已证实下界': float(r['joint_recall_lower']), 'F1_已证实下界': float(r['joint_f1_lower'])})
    write(OUT / '主结果_总体_类型_期刊_六组.csv', mainrows)
    ci = [r for r in read(OUT / 'full_gold_confidence_intervals.csv') if r['level'] == 'overall' and r['equivalence'] == 'stereo_sensitive']
    cipara = '；'.join(f"{r['metric'].replace('joint_', '').replace('_lower', '')}: {pct(r['ci95_low'])}–{pct(r['ci95_high'])}" for r in ci)
    report = f'''# 化合物—结构—全部指定活性联合评价

计算日期：2026-09-05。本文结果是与用户提供的 Gold 的一致性评价，不是重新阅读全部论文后确认绝对真值。未调用外部 LLM、PubChem 或其他收费 API；未改动原始预测、Gold 或生产 Agent。

## 1. 主结论

扫描60篇论文、3,540条原始活性预测及3,219条活性Gold。活性Gold含1,334个逐篇化合物身份；排除EJMC_DEGRADER_05的蛋白片段偶联实体P-SETDB1-4（NO-SMILES）后，联合主分析分母为1,333个化合物，来自59篇有可计分实体的论文。

已确认 **1,149个化合物的结构及全部指定活性同时正确**。导出2,647条正确匹配的Gold范围词条，另在JSON中保留辅助靶点关系。这是按篇目及编号/名称确定的1,149个实体，不是跨文章去重后的1,149种独特结构。

其中1,098个实体至少具有一个非TARGET_ONLY端点，51个实体的Gold仅要求靶点关系；2,647条匹配词条中69条为TARGET_ONLY，其余2,578条为指定端点（PK与other_targets仍按完整语义行计数）。不能把这些词条全部称为独立的数值测定结果。

{table([overall])}

这是**相对于活性Gold身份覆盖范围的联合指标下界**，不是所有输出的无条件Precision。7个尚未裁决的实体保留在分母，但不计为已正确，也不宣称是已确认错误。如果7个全部通过裁决，上界为Precision {pct(overall['joint_precision_upper'])}、Recall {pct(overall['joint_recall_upper'])}、F1 {pct(overall['joint_f1_upper'])}。这是未决项敏感性界限，不是置信区间。

对主指标下界按论文聚类bootstrap 2,000次（固定种子20260905），95%百分位区间为：{cipara}。区间不包含Gold标注错误的不确定性；组间差异尚未作因果解释或显著性结论。

## 2. 什么叫“全部正确”

1. 单位为同一篇论文中一个明确编号/名称对应的化合物。编号保留大小写，`1a`与`1A`、`a1`与`A1`不混用；仅采用该篇明确的编号—名称关联。既不跨篇合并，也不凭SMILES相同借用另一编号的活性或结构。
2. 从原始最终导出的`compounds_smiles.csv`读取SMILES，不用Gold回填预测。RDKit 2026.03.1解析并比较canonical isomeric SMILES。异构SMILES表达可等价，但手性、连接、盐/电荷形式均保留；本次不做脱盐、中和或互变异构体合并。多个冲突候选不能因其中一个正确而通过。
3. 活性继承已完成的逐条Gold核对：该化合物所有Gold范围词条均正确，且没有额外错误词条才算完整。缺一条即不完整，错一条即不正确；二者可并存。只检查论文类型prompt要求的正文活性，不加入SI活性或范围外活性。
4. TARGET_ONLY按用户确定的标准核对靶点关系；PK/other_targets按完整语义行评分。仅遗漏±SD不罚；原文页码、位置、证据定位字段不进入本次评分。
5. Gold未覆盖的额外TARGET_ONLY关系不默认正确或错误。已有Gold化合物若仅因这种关系不能裁决，标为待定。预测中另外223个未进入活性Gold的身份单列（其中192个有SMILES及关系输出），不冒充已确定FP或TP。因此最终投稿前仍须补齐这部分范围裁决。

## 3. 分母与公式

- N：全部分子性活性Gold身份，1,333。不把“结构Gold缺失”当成删除理由，故JMC_INHIBITOR_34的40个化合物、41条缺失活性仍影响主分析召回率。
- M：N所覆盖的身份中，原始数据同时含非空SMILES及至少一条范围内活性/靶点关系输出的化合物，共1,230。SMILES非法也属于提交了预测，而不是通过过滤使Precision虚高；无SMILES或无活性则没有形成联合记录。
- T：结构正确且所有指定活性完整正确的身份，共1,149。
- U：仍可能完全正确但缺少裁决依据的身份，共7。
- 已证实下界：Precision=T/M，Recall=T/N，F1=2T/(M+N)。因此本次分别为1149/1230、1149/1333、2298/2563。
- 在悲观计数情景中，FP*=M−T=81，FN*=N−T=184；两者各含7个未决项，不能说81个都是已确认错误。全量N=1149已正确+177已知不完整+7待定。
- 本任务没有自然定义的真阴性TN，因此不报告传统二分类Accuracy=(TP+TN)/(TP+FP+FN+TN)。若论文使用“完整记录准确率”，必须写明指T/N，即本次与Recall相同的完整正确恢复率86.20%，不能把它混称为Precision。

只在两类Gold明确对齐的子集分析时：N={paired['paired_gold_compounds']}、M={paired['submitted_triplets']}、T={paired['confirmed_complete']}，Precision={pct(paired['joint_precision_lower'])}、Recall={pct(paired['joint_recall_lower'])}、F1={pct(paired['joint_f1_lower'])}。这个子集覆盖58篇具有可配对分子的论文，不能用它代替全量主结果。此前单结构的高Precision与活性词条Precision也不能相乘得到联合完整率。

## 4. 分层结果

以下均使用全量分子性活性Gold、保留结构缺失，按计数汇总的micro指标，非各篇百分比的简单平均。

{table([r for r in full if r['level'] in ['article_type', 'journal']])}

{table([r for r in full if r['level'] == 'six_group'])}

两种结构等价定义均有独立结果。Connectivity-only主口径确认{conn['confirmed_complete']}个，Precision={pct(conn['joint_precision_lower'])}、Recall={pct(conn['joint_recall_lower'])}、F1={pct(conn['joint_f1_lower'])}，与手性敏感结果相同。JMC_AGONIST_23的Danuglipron对应的两条结构Gold不仅立体标注不同，RDKit规范化后的连接结构也不同，因此两种口径都保留待裁决。不得把Gold歧义当成已确认的模型结构错误。

## 5. 具体不足与待裁决

在手性敏感、两类Gold明确对齐的1,286个实体中：1,149完整正确，49仅结构未通过，82仅活性未通过，3两者都未通过，3因额外靶点关系尚待裁决。结构侧52个未通过包含51个缺SMILES、1个连接错误（JMC_AGONIST_21/54），不能统一称为52个错误SMILES。

Gold对齐不足：46个活性Gold身份没有结构Gold对应项，其中JMC_INHIBITOR_34占40个；另外1个Danuglipron为结构Gold歧义，1个NO-SMILES非分子实体排除。46个缺结构Gold中，43个已经因为活性不完整而不能成为正确联合记录；3个JMC_INHIBITOR_11/10、11、12活性正确且有结构输出，需补结构Gold才能裁决。没有用预测SMILES替它们生成Gold。

7个最直接影响当前指标上下界的条目：

| 文章 | 化合物 | 待裁决原因 |
|---|---|---|
| EJMC_AGONIST_09 | 2d | 额外靶点关系未被活性Gold覆盖 |
| EJMC_INHIBITOR_09 | 19 | 额外靶点关系未被活性Gold覆盖 |
| JMC_INHIBITOR_35 | 37 / AB801 | 额外靶点关系未被活性Gold覆盖 |
| JMC_AGONIST_23 | Danuglipron | 两条结构Gold的连接与立体标注不一致，G01225与G01276 |
| JMC_INHIBITOR_11 | 10 | 缺少可对齐的结构Gold |
| JMC_INHIBITOR_11 | 11 | 缺少可对齐的结构Gold |
| JMC_INHIBITOR_11 | 12 | 缺少可对齐的结构Gold |

此外，223个预测独有身份仍需Gold范围裁决，不能因为不在这7项之中就认为已处理。这是影响“整个系统输出Precision”能否定稿的另一项工作。

## 6. 可用于论文的方法与结果文字

我们以“论文—化合物身份”为联合评价单元，将原始输出结构与该化合物的全部范围内活性记录联合计分。结构正确性通过RDKit生成的保留立体信息的规范SMILES与结构Gold比较确定；活性正确性依据冻结的论文类型特异性定义，要求所有Gold活性词条被完整、正确恢复，且不存在错误的额外活性。仅缺少标准差不计错，原文定位字段不计分。仅当结构与全部指定活性同时通过时，该化合物才计为完整正确记录。排除1个非分子性实体后，在1,333个Gold化合物中，系统输出1,230个含结构与活性信息的联合记录，其中1,149个已确认完全正确，联合Precision、Recall与F1的已证实下界分别为93.41%、86.20%与89.66%。7个未裁决实体保留在分母并单独报告。上述指标限定于活性Gold覆盖的化合物身份；预测独有且Gold未覆盖的关系不据缺席直接判错，另列待裁决清单。

此段需在完成Gold争议裁决及独立测试划分后按最终数字更新。不能据此宣称“系统全量输出免人工核对且100%可入库”。1,149条是在事后用Gold筛选得到，并非模型在未知论文中能预先无误识别出的自动入库集合。

## 7. 数据及复算

- {link('主结果（总体、类型、期刊、六组）', OUT / '主结果_总体_类型_期刊_六组.csv')}。
- {link('全量口径逐篇计数', OUT / 'full_gold_article_metrics.csv')}与{link('论文级bootstrap区间', OUT / 'full_gold_confidence_intervals.csv')}。
- {link('1,149个完整正确实体', OUT / 'complete_correct_compounds.csv')}；{link('对应2,647条匹配词条', OUT / 'complete_correct_activity_rows.csv')}；{link('结构及全部词条嵌套JSON', OUT / 'complete_correct_records.json')}。
- {link('逐化合物联合审计', OUT / 'compound_joint_audit.csv')}、{link('身份对齐审计', OUT / 'identity_alignment_audit.csv')}、{link('7项待裁决', OUT / 'needs_adjudication.csv')}、{link('所有未覆盖及排除项', OUT / 'unresolved_and_excluded.csv')}。
- {link('输入文件SHA-256', OUT / 'input_manifest.csv')}、{link('验证记录', OUT / 'validation.json')}。
- 实现：{link('evaluate_joint_structure_activity.py', ROOT / 'auxiliary_scripts/evaluate_joint_structure_activity.py')}中的`label`、`resolve`、`structure_state`、`metrics`、`main`。活性判定继承{link('evaluate_activity_gold.py', ROOT / 'auxiliary_scripts/evaluate_activity_gold.py')}及其审计输出。未重跑生产提取。

复算命令（项目根目录）：

```powershell
& D:/Users/miniconda3/envs/medchem-agent/python.exe -X utf8 auxiliary_scripts/evaluate_joint_structure_activity.py
& D:/Users/miniconda3/envs/medchem-agent/python.exe -X utf8 -m unittest discover -s tests -p test_joint_structure_activity.py -v
& D:/Users/miniconda3/envs/medchem-agent/python.exe -X utf8 auxiliary_scripts/package_joint_structure_activity.py
```

全部120份活性输入SHA-256与上一轮活性核对时的记录一致；结构Gold重新canonicalize后与冻结值无差异。新加入12个边界/回归测试，包含大小写编号、限定篇目的日期修复、手性、同分子式不同连接、结构冲突、非法SMILES混入、零分母与导出守恒。复算包保存输入副本及路径/哈希映射，原始路径迁移时需调整脚本输入根目录；包中不包含论文PDF。
'''
    (OUT / '联合结构活性评价报告.md').write_text(report, encoding='utf-8')
    # Capture all concrete inputs, including prior activity verdicts, without changing them.
    entries = read(OUT / 'input_manifest.csv')
    extra = [ROOT / 'auxiliary_scripts/package_joint_structure_activity.py', ROOT / 'tests/test_joint_structure_activity.py',
             ROOT / 'auxiliary_scripts/evaluate_activity_gold.py', ROOT / 'docs/activity_benchmark/activity_gold_semantic_decisions_20260905.json']
    archive_index = []
    zip_path = OUT / '联合结构活性评价_数据与复算包.zip'
    with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as z:
        for i, e in enumerate(entries, 1):
            p = Path(e['path'])
            arc = f'inputs/{i:03d}/{p.name}'
            assert hashlib.sha256(p.read_bytes()).hexdigest() == e['sha256'], p
            z.write(p, arc)
            archive_index.append({**e, 'archive_path': arc})
        for p in extra:
            z.write(p, 'code/' + p.name)
        for p in OUT.iterdir():
            if p.is_file() and p.suffix in {'.csv', '.json', '.md'} and p.name not in {'delivery_checksums.json', 'archive_input_index.csv'}:
                z.write(p, 'results/' + p.name)
        write(OUT / 'archive_input_index.csv', archive_index)
        z.write(OUT / 'archive_input_index.csv', 'archive_input_index.csv')
    checks = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.iterdir() if p.is_file() and p.name != 'delivery_checksums.json'}
    (OUT / 'delivery_checksums.json').write_text(json.dumps(checks, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({'complete_compounds': overall['confirmed_complete'], 'pending': len(pending), 'files_hashed': len(checks), 'archive_bytes': zip_path.stat().st_size}, ensure_ascii=False))


if __name__ == '__main__':
    main()
