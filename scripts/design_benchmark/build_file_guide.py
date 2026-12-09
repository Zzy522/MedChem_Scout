"""Build an organizer file guide and local searchable inventory; never resample."""
from pathlib import Path
from urllib.parse import quote
from datetime import datetime
import csv, hashlib, html, json, os

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/project_summary_20261016'
HTML=[]; MD=[]; LINKS=[]
GENERATED={'file_guide.html','file_guide.md','file_inventory.csv','file_inventory.json','file_guide_validation.json'}
def link(path,label=None):
    p=ROOT/path
    assert p.exists(), path
    rel=Path(os.path.relpath(p, OUT)).as_posix(); LINKS.append(rel)
    return (f'<a href="{quote(rel,safe="/")}">{html.escape(label or path)}</a>',f'[{label or path}]({quote(rel,safe="/")})')
def heading(text): HTML.append('<h2>'+html.escape(text)+'</h2>'); MD.extend(['','## '+text,''])
def para(text): HTML.append('<p>'+html.escape(text)+'</p>'); MD.extend([text,''])
def item(path,label,description=''):
    h,m=link(path,label)
    HTML.append('<p>'+h+(' — '+html.escape(description) if description else '')+'<br><code>'+html.escape(path)+'</code></p>')
    MD.extend(['- '+m+('：'+description if description else ''),'  - 路径：`'+path+'`'])
def table(head,rows):
    HTML.append('<div class="scroll"><table><tr>'+''.join('<th>'+html.escape(x)+'</th>' for x in head)+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in row)+'</tr>' for row in rows)+'</table></div>')
    MD.extend(['| '+' | '.join(head)+' |','| '+' | '.join('---' for x in head)+' |']+['| '+' | '.join(str(x) for x in row)+' |' for row in rows]+[''])

def category(path):
    if path.startswith('runs/'):return '上游抽取库'
    if path.startswith('scripts/'):return '分析脚本'
    if path.startswith('skill_packages/'):return '技能项目副本'
    name=path.split('/')[1]
    return {
        'curated_design_20261015':'精品库与五起点', 'design_F0_20261016':'九路线整合与评价',
        'fullkb_top15_20261016':'完整库固定15三重复','project_summary_20261016':'总报告与当前专家包',
        'scaffold_audit_20261016':'骨架与筛选审计','silver_standard_20261016':'独立银标准核验',
        'independent_selection_20261016':'历史允许弃选三重复', 'design_benchmark_20261015':'历史七路线',
        'design_expansion_20261016':'历史八路线生成', 'design_evaluation_20261016':'历史八路线评价',
        'medchem_skills_bundle_20261016':'技能说明', 'skill_validation_20261016':'技能验证'
    }.get(name,'其他输出')

def main():
    protected_paths=[OUT/'expert_focus_public.zip', OUT/'expert_full_public.zip',
                     OUT/'expert_focus/public/review.html',OUT/'expert_full/public/review.html',
                     OUT/'private/blind_key.json',OUT/'expert_protocol.json']
    protected={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in protected_paths}
    heading('从哪里开始看')
    para('工作区根目录：D:/Work/YJS/Agent/MedChem_ScoutV2。生成、筛选、图表与汇总结果主要在 outputs/；最初MedChem_Scout抽取库在 runs/general_validation/all_papers/deliverables/。本文件是组织者导航，含路线、来源和私有映射入口，不是给盲评专家的材料。')
    item('outputs/project_summary_20261016/index.html','项目总入口','查看任务全貌、总体结果和下一步评价安排。')
    item('outputs/project_summary_20261016/report.md','完整汇总报告','已有数据、结论边界、专家评价与后续实验计划；结合下方最新骨架审计阅读。')
    item('outputs/design_F0_20261016/integrated/library_review.html','九路线生成后的初筛50与历史规则Top15','按靶点、路线和分支看结构、理由；含F0。')
    item('outputs/fullkb_top15_20261016/selection_review.html','最新F/F0完整库三重复Top15','按R1/R2/R3看固定15、无名额推荐与逐分子理由。')
    item('outputs/scaffold_audit_20261016/index.html','最新骨架与筛选流程审计','Top50实际公式、提示词、新版骨架指标及局限。')
    para('当前九条路线为A、B1、B2、B3、C、D、E、F、F0；两个靶点各9个生成库。activity表示活性假设优先，novelty表示结构新颖优先；两者均不是已验证活性。不存在一份可以不标版本、跨所有方法合并解释的“最终15名单”。')

    heading('重点包和完整包分别是什么')
    table(['项目','重点包','完整包'],[
        ['用途','优先比较F与F0，减少专家工作量','扩展比较全部九条路线，并保留F/F0最新R1样本'],
        ['去重结构数','176：NLRP3 86、GSPT1 90','843：NLRP3 417、GSPT1 426'],
        ['来源归属数','180','930'],
        ['随机合格层','2靶点×2路线×15＝60','2靶点×9路线×15＝270'],
        ['历史规则最终层','不作为额外来源层纳入','2靶点×9路线×2分支×15＝540'],
        ['最新完整库R1最终层','2靶点×2路线×2分支×15＝120','同样120'],
        ['批次数','6批，每批不超过40个','22批，每批不超过40个'],
        ['评分内容','可行／无感／拒绝，备注可选','相同'],
        ['包含R2/R3全部名单吗','不包含；保留在稳定性分析文件中','不包含；保留在稳定性分析文件中']])
    para('来源归属数大于结构数，是因为同一结构可以出现在不同路线或分支；专家只需对同一匿名结构评价一次。重点包是完整包的结构子集，匿名ID共用；先完成重点包后，可在完整包导入已有评分并补评剩余结构。两包不是独立重复，不能把重叠评分当成两份证据。完整包也不是全部17,220条生成记录或所有历史输出的总压缩包。')
    para('随机样本来自全部共同合格池，不是从Top50中抽样。最新R1固定Top15全部纳入，未按“无名额推荐”删掉模型不认可者。完整包的历史规则最终层与最新R1层应分开分析；它们采用不同选择程序。')
    item('outputs/project_summary_20261016/expert_focus_public.zip','给专家：重点包ZIP','建议先发这一份；解压后打开review.html，保留整个公开包。')
    item('outputs/project_summary_20261016/expert_focus/public/review.html','预览重点包HTML')
    item('outputs/project_summary_20261016/expert_full_public.zip','给专家：完整包ZIP','需要比较九条路线时使用。')
    item('outputs/project_summary_20261016/expert_full/public/review.html','预览完整包HTML')
    item('outputs/project_summary_20261016/expert_protocol.json','专家评价冻结协议','评价终点、缺失处理、揭盲与比较层次。')
    item('outputs/project_summary_20261016/expert_returns/README.txt','专家结果回收位置与说明','专家导出的JSON/CSV放在本目录；当前协议仍记录真人评分待回收。')
    item('outputs/project_summary_20261016/private/assignments.csv','组织者：分配表','E01–E03为待分配编号。')
    item('outputs/project_summary_20261016/private/route_mapping.csv','组织者：路线映射表','含盲评来源，不发给盲评专家。')
    item('outputs/project_summary_20261016/private/blind_key.json','组织者：完整匿名ID映射')
    para('旧专家表单、多维评分ZIP和旧F0/F子包已清理。本轮只使用本节project_summary_20261016中的重点包与完整包。两个包及其匿名ID、候选与现有评分回收文件保持原样。')

    heading('数据链：原始抽取库 → 精品库 → 五起点')
    for t,title in [('nlrp3','NLRP3'),('gspt1','GSPT1')]:
        item(f'runs/general_validation/all_papers/deliverables/{t}/knowledge.json',title+'原始抽取知识库','同目录有knowledge.sqlite、knowledge.xlsx、compounds.csv、observations.csv、sar_statements.csv、evidence.csv和source_manifest.json。')
        item(f'outputs/curated_design_20261015/{t}/library/curated_knowledge.json',title+'设计用冻结精品库','library/中另有结构表、定量表、设计知识表、删除记录与summary。')
        item(f'outputs/curated_design_20261015/{t}/selection/selection_report.html',title+'五起点报告','同目录selected_molecules.json/csv/sdf为名单；structures.png及molecule_1.svg…5.svg为结构图。')
    para('本轮设计用精品库：NLRP3 519个结构，GSPT1 343个结构。定性SAR沿用上游，未自动复核；不把它转换成实测数值。精品库的来源路径和哈希在curated_knowledge.json的provenance中。')
    item('outputs/silver_standard_20261016/deliverables/index.html','独立银标准核验结果','另一个数据质量任务的正式交付，不是本轮设计所用冻结库的自动替代版本。')
    item('outputs/silver_standard_20261016/NLRP3_GSPT1_silver_standard_20261016.zip','银标准核验ZIP','包含审核和补充数据；draft/是草稿，优先使用deliverables/。')

    heading('生成分子和两类50/15库在哪里')
    item('outputs/design_F0_20261016/integrated','九路线完整分子数据目录','按靶点nlrp3/gspt1，再按A/B1/B2/B3/C/D/E/F/F0分目录。')
    para('每个路线目录使用相同文件命名。示例：outputs/design_F0_20261016/integrated/nlrp3/F/。总体有17,220条保存归属，17,201条路线内完整性有效且唯一记录，15,725条共同合格归属；这些不是跨所有路线去重后的结构总数。')
    table(['文件名','含义'],[
        ['generation.json、generated.csv','保存的生成分子；generation.json还含生成元数据'],
        ['calculated.json','计算性质、SA、警示、近邻相似度及数值过滤结果'],
        ['initial_review_candidates.json','历史初筛规则评估的输入候选'],
        ['initial_results.json','两个初筛分支及规则理由'],
        ['initial_activity.csv/sdf、initial_novelty.csv/sdf','每路线每靶点两个50库'],
        ['full_results.json','历史规则复筛结果；不等于最新独立三重复'],
        ['full_activity.csv/sdf、full_novelty.csv/sdf','每路线每靶点历史规则两个15库'],
        ['design_trace/（存在时）','生成/组合展开的过程记录']])
    para('共36个初筛分支×50＝1,800条归属；历史36个最终分支×15＝540条归属。不同分支或路线可能有相同结构。initial和full这些历史文件名保持原样，含义应按本表解释。')
    item('outputs/design_F0_20261016/integrated/nlrp3/F','示例：NLRP3/F路线文件夹')
    item('outputs/design_F0_20261016/integrated/inputs/tasks.json','共同五起点、模板及目标')
    item('outputs/design_F0_20261016/private','F0隔离生成记录及原始来源映射','组织者追溯使用，含设计族、读取日志与冻结生成。')
    item('outputs/design_F0_20261016/protocol.json','F0比较协议','F与F0使用历史生成结果，不是等计算预算的严格随机对照。')

    heading('最新完整知识库三重复：最终名单、理由和稳定性')
    item('outputs/fullkb_top15_20261016/index.html','最新三重复入口')
    item('outputs/fullkb_top15_20261016/report.md','三重复结果报告')
    item('outputs/fullkb_top15_20261016/selections','全部R1/R2/R3导出名单','路径：selections/R1或R2或R3/nlrp3或gspt1/F或F0/。')
    item('outputs/fullkb_top15_20261016/selections/R1/nlrp3/F','示例：R1/NLRP3/F最新名单','activity_top15.*、novelty_top15.*为固定15；activity_unconstrained.*、novelty_unconstrained.*为全部无名额推荐。格式CSV/JSON/SDF。')
    para('仅F/F0参与最新三重复：2靶点×2路线×2分支＝8个冻结50池。每轮各池固定15，共24份15名单、360条入选归属；所有50都评审，共1,200条评审记录。R1是预先指定的主要版本，R2/R3用于稳定性。无名额推荐不受15限制，可以0个或超过15，也不一定是固定15的子集。')
    item('outputs/fullkb_top15_20261016/all_assessments.csv','全部1,200条逐分子评审','包含未入选候选、排名、无名额推荐及理由；另有同名JSON。')
    item('outputs/fullkb_top15_20261016/reviewers','各评审者原始输出及访问日志')
    item('outputs/fullkb_top15_20261016/common/review_instructions.md','完整提示词','common/还有完整精品库副本和匿名候选输入。')
    item('outputs/fullkb_top15_20261016/stability_summary.csv','稳定性汇总','另见pairwise_stability、selection_frequency、selection_counts、historical_overlap等CSV/JSON。')
    item('outputs/fullkb_top15_20261016/reading_coverage_review.json','知识库读取覆盖审计')
    item('outputs/fullkb_top15_20261016/evidence_spotcheck.md','证据引用抽查及限制')
    para('有限证据、允许不足15的旧独立三重复文件已按用户要求清理。当前保留完整知识库、固定15加独立推荐的R1/R2/R3；报告中已有的旧版比较汇总仅用于方法背景。')

    heading('总体指标、化学空间图和结构图片在哪里')
    item('outputs/design_F0_20261016/evaluation/metrics.html','九路线总体指标HTML','总体指标优先看含F0的这个版本。')
    item('outputs/design_F0_20261016/evaluation/metrics.csv','总体指标数据','同目录metrics.json、equal_n_summary.csv、equal_n_repeats.csv、generation_efficiency.csv、route_overlap.csv。')
    item('outputs/design_F0_20261016/evaluation/report.md','九路线指标报告','骨架解释结合最新scaffold_audit报告阅读。')
    item('outputs/design_F0_20261016/evaluation/strategy_and_space/chemical_space.html','九路线化学空间交互图','包含叠加和逐层筛选；这里final指历史规则Top15，不是最新完整库R1/R2/R3。')
    item('outputs/design_F0_20261016/evaluation/strategy_and_space/figures','化学空间PNG/PDF图片','文件名为靶点_pca或tsne_阶段_overlay或routes；screening_grid为筛选阶段对照。')
    item('outputs/design_F0_20261016/evaluation/strategy_and_space/nlrp3_coordinates.csv','NLRP3降维坐标')
    item('outputs/design_F0_20261016/evaluation/strategy_and_space/gspt1_coordinates.csv','GSPT1降维坐标')
    item('outputs/design_F0_20261016/evaluation/strategy_and_space/embedding_protocol.json','降维方法与参数','同目录space_data.json、space_memberships.csv、stage_counts.csv记录点、归属和阶段。')
    item('outputs/design_F0_20261016/evaluation/strategy_and_space/review_by_strategy.html','历史样本按路线显示的结构HTML','组织者查看版本，来源已显示，不给盲评专家；不是当前简化评分表的替代。')
    item('outputs/fullkb_top15_20261016/figures','最新三重复统计图PNG/PDF','top15_jaccard、rank_spearman_all50、unconstrained_recommendation；audit_R1_*为结构检查图。')
    item('outputs/design_F0_20261016/structure_checks','F0生成及历史最终分子的结构检查PNG')
    item('outputs/project_summary_20261016/expert_structure_preview.png','专家样本结构预览图')
    para('完整候选的结构图片有许多是内嵌SVG，直接包含在library_review.html、selection_review.html及专家review.html中，不一定都有逐分子独立PNG文件。可导出的分子结构本体使用各目录SDF或SMILES表。')

    heading('最新骨架诊断、评分规则与结论分析')
    item('outputs/scaffold_audit_20261016/report.md','最新审计结论','旧等量Murcko并非新核心数；通用框架、环拓扑、核心保留等解释。')
    item('outputs/scaffold_audit_20261016/summary.csv','18组骨架诊断汇总')
    item('outputs/scaffold_audit_20261016/molecule_diagnostics.csv','15,725条合格归属的逐分子诊断','另有JSON；包含SMILES、骨架、原核心保留和新环标记。')
    item('outputs/scaffold_audit_20261016/selection_funnel.csv','实际初筛漏斗')
    item('outputs/scaffold_audit_20261016/top50_selection_order.csv','Top50选入顺序及分数','已保存名单的动态分数还原，不是重筛结果。')
    item('scripts/design_benchmark/direct_review.py','固定核心规则与历史SAR加减分源码')
    item('scripts/design_benchmark/expanded_finish.py','开放核心规则、分支分数和多样性选择源码')
    item('scripts/design_benchmark/screen.py','性质过滤、警示及desirability源码')
    para('结论使用边界：P/N/B/R是Agent设定的未校准启发分，不能当作效力、毒性或成功概率；原初筛50和历史规则15受这些规则影响。最新独立评审虽不用该打分公式，仍受前置50池限制。现在可描述结构空间、规则筛选及模型偏好，尚不能证明实际活性提升或知识库的因果贡献。真人专家结果与新分子实验结果尚未完成，不能在现有报告中视为已有验证。')

    heading('当前保留目录、技能和复现材料')
    table(['目录（均相对outputs/）','版本/用途'],[
        ['curated_design_20261015/','设计用精品库及各靶点五起点；日期较早但仍是当前设计的数据来源'],
        ['design_F0_20261016/','F0增补＋九路线整合＋九路线评价'],
        ['fullkb_top15_20261016/','完整库、固定15＋独立推荐的新三重复'],
        ['project_summary_20261016/','当前总入口、重点/完整专家包、本导航'],
        ['scaffold_audit_20261016/','新增骨架及筛选流程审计'],
        ['silver_standard_20261016/','独立原始数据质量核验，不自动回填本轮冻结库'],
        ['medchem_skills_bundle_20261016/、skill_validation_20261016/','技能说明、打包清单及验证材料']])
    item('skill_packages','项目技能副本','技能文件与辅助脚本；已生成结果是否满足严格验证仍应以实际执行和审计为准。')
    item('scripts/design_benchmark','本轮生成、筛选、评价与制表脚本','不同历史输出目录还有reproducibility或reproducibility_scripts快照。不要为查看结果直接重跑可能改写输出或重新采样的脚本。')
    para('各阶段source_hashes、packet_hashes、review_output_hashes、validation和protocol文件记录来源、冻结及验证。旧七/八路线目录、旧允许弃选三重复、旧表单、备份和银标准draft已清理；当前日期较早的精品库及规则Top15仍是最新完整流程所需来源，不因日期而删除。历史访问日志和脚本快照保留执行时路径，部分历史脚本不再支持直接按旧路径重跑。当前数据、图表与专家包已核验；脚本和环境描述不等于打包全部模型权重或运行环境。')
    item('outputs/project_summary_20261016/maintenance/cleanup_20261016/report.md','旧版本清理报告','删除范围、释放空间、保留内容与完整性核验。')
    item('outputs/project_summary_20261016/maintenance/cleanup_20261016/provenance_note.md','清理后来源路径说明','历史哈希/日志内的旧路径不再作为当前导航。')

    heading('全部文件检索与清单范围')
    para('下方快照逐文件列出outputs/全部文件、上游正式deliverables/、skill_packages/和scripts/design_benchmark/。包含历史与辅助文件，不表示每份都属于最新结论。可搜索靶点、路线、文件名或.png/.pdf/.sdf等后缀。不扫描.env、密钥、模型缓存或整个运行环境；本导航自身五个生成文件不计入快照，清单无文件内容。')
    inventory=[]
    for base in ['outputs','runs/general_validation/all_papers/deliverables','skill_packages','scripts/design_benchmark']:
        for p in sorted((ROOT/base).rglob('*')):
            if not p.is_file() or (p.parent==OUT and p.name in GENERATED):continue
            path=p.relative_to(ROOT).as_posix()
            inventory.append({'path':path,'category':category(path),'extension':p.suffix.lower(),
                'bytes':p.stat().st_size,'href':quote(Path(os.path.relpath(p,OUT)).as_posix(),safe='/')})
    (OUT/'file_inventory.json').write_text(json.dumps(inventory,ensure_ascii=False,indent=2),encoding='utf-8')
    with (OUT/'file_inventory.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(inventory[0]));w.writeheader();w.writerows(inventory)
    para(f'清单共{len(inventory):,}个文件，约{sum(r["bytes"] for r in inventory)/1024/1024:.1f} MiB（包含历史副本/压缩包，不是独立数据规模）。')
    item('outputs/project_summary_20261016/file_inventory.csv','下载全部文件清单CSV')
    item('outputs/project_summary_20261016/file_inventory.json','下载全部文件清单JSON')
    HTML.append('<div class="toolbar"><input id="search" placeholder="搜索文件路径，例如 gspt1 / activity_top15 / .png"><select id="category"><option value="">全部分类</option>'+''.join('<option>'+html.escape(c)+'</option>' for c in sorted({r['category'] for r in inventory}))+'</select><button id="prev">上一页</button><button id="next">下一页</button><span id="count"></span></div><div class="scroll"><table><thead><tr><th>文件（点击打开）</th><th>分类</th><th>大小 KiB</th></tr></thead><tbody id="files"></tbody></table></div>')
    script='''let page=0;const size=100,q=document.getElementById('search'),cat=document.getElementById('category');function render(){const term=q.value.trim().toLowerCase();const rows=DATA.filter(r=>(!term||r.path.toLowerCase().includes(term))&&(!cat.value||r.category===cat.value));const pages=Math.max(1,Math.ceil(rows.length/size));page=Math.max(0,Math.min(page,pages-1));const body=document.getElementById('files');body.replaceChildren();for(const r of rows.slice(page*size,(page+1)*size)){const tr=document.createElement('tr'),td=document.createElement('td'),a=document.createElement('a');a.href=r.href;a.textContent=r.path;td.append(a);tr.append(td);for(const x of [r.category,(r.bytes/1024).toFixed(1)]){const c=document.createElement('td');c.textContent=x;tr.append(c)}body.append(tr)}document.getElementById('count').textContent=`${rows.length}个文件 · 第${page+1}/${pages}页`;document.getElementById('prev').disabled=page===0;document.getElementById('next').disabled=page+1>=pages}q.addEventListener('input',()=>{page=0;render()});cat.addEventListener('change',()=>{page=0;render()});document.getElementById('prev').onclick=()=>{page--;render()};document.getElementById('next').onclick=()=>{page++;render()};render();'''
    title='两靶点分子设计项目：全部文件导航与专家包说明'
    content='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+title+'</title><style>body{font:16px/1.75 system-ui;max-width:1300px;margin:30px auto;padding:0 24px;background:#f4f7f6;color:#243d35}h1{font-size:29px}h2{margin-top:40px;font-size:23px}a{color:#12694e}code{font-size:13px;overflow-wrap:anywhere;color:#596961}.notice{background:#fff0d3;padding:15px;border-left:4px solid #bd8a25}table{border-collapse:collapse;background:white;width:100%;font-size:14px}th,td{padding:9px;border:1px solid #ccdcd4;text-align:left;overflow-wrap:anywhere}th{background:#e0ece5}.scroll{overflow:auto}.toolbar{display:flex;gap:8px;flex-wrap:wrap;align-items:center;margin:15px 0}input{min-width:320px;flex:1}input,select,button{font:inherit;padding:7px}</style><h1>'+title+'</h1><p class="notice">组织者文件：包含路线、模型结果和私有映射入口，不要将本页发给盲评专家。更新日期：2026-10-16。</p><p><a href="index.html">返回项目总入口</a> · <a href="file_guide.md">下载文字版文档</a></p>'+''.join(HTML)+'<script>const DATA='+json.dumps(inventory,ensure_ascii=False).replace('<','\\u003c')+';'+script+'</script></html>'
    (OUT/'file_guide.html').write_text(content,encoding='utf-8')
    (OUT/'file_guide.md').write_text('# '+title+'\n\n更新日期：2026-10-16。仅供组织者；全部路径相对工作区根目录。\n'+ '\n'.join(MD)+'\n',encoding='utf-8')
    p=OUT/'index.html'; s=p.read_text(encoding='utf-8')
    if 'href="file_guide.html"' not in s:s=s.replace('<nav>','<nav><a href="file_guide.html">全部文件导航与专家包说明</a>',1)
    p.write_text(s,encoding='utf-8')
    assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in protected.items())
    assert all((OUT/rel).exists() for rel in LINKS)
    validation={'created_at':datetime.now().isoformat(),'inventory_file_count':len(inventory),
        'inventory_bytes':sum(r['bytes'] for r in inventory),'catalog_links_verified':len(LINKS),
        'protected_expert_files_unchanged':protected,'scope':['outputs','runs/general_validation/all_papers/deliverables','skill_packages','scripts/design_benchmark'],
        'excluded_self_files':sorted(GENERATED),'candidate_selection_changed':False}
    (OUT/'file_guide_validation.json').write_text(json.dumps(validation,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in validation.items() if k not in ['protected_expert_files_unchanged']},ensure_ascii=False))

if __name__=='__main__':main()
