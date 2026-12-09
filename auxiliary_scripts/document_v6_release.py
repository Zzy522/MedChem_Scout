"""Synchronize release prose with the user-confirmed strict scoring protocol."""
from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
O=R/'outputs/MedChemAgent_FINAL_20260917'
a=json.loads((O/'activity_analysis.json').read_text(encoding='utf-8'))
j=json.loads((O/'joint_analysis.json').read_text(encoding='utf-8'))
protocol='''按用户最终确认，沿用相对严格的完整词条匹配标准。TP为与保留Gold词条一对一完整匹配的预测；FP包括值或条件不匹配，以及Gold内化合物的额外未匹配端点；FN为未恢复的Gold词条。Gold外化合物、原有明确辅助范围及已裁定排除的参考记录不评分。额外未匹配端点属于基准中的FP，但不等于已经回原文证实该事实错误。

P=TP/(TP+FP)，R=TP/(TP+FN)，F1=2TP/(2TP+FP+FN)。不将多个不完整预测片段拼成一个TP。每个原始预测UID都进入汇总账本；未受Gold变更影响的原有TP/FP保持不变，只对受影响组使用已完成的语义核对缓存。本次没有重新调用LLM。一个化合物可以遗漏某条Gold记录，同时另有错误或额外未匹配记录，因此可以同时标记Missing和Error。

化合物完整活性要求该实体全部保留Gold词条均恢复且没有FP；联合正确还要求实际联合输出中的结构正确。模型辅助核对不是独立专家原文核验，不应据此宣称Gold绝对无误。
'''
p=O/'最新数据与作图说明.md'
s=p.read_text(encoding='utf-8').replace('数据与作图说明（更新中）','数据与作图说明（V6严格口径修正版）')
start=s.index('## 评价范围');end=s.index('## 正文组图')
s=s[:start]+'## 评价范围\n\n'+protocol+'\n'+s[end:]
s=s.replace('原始预测中支持、矛盾、不评分记录数量，展示评价覆盖范围。','原始预测中完整匹配、不匹配、不评分记录数量，展示评价覆盖范围；不匹配不均代表已证实的事实错误。')
start=s.index('## 更新后的主结果')
labels=['结构','活性完整词条','化合物完整活性','实际结构—活性联合记录']
table='| 评价层级 | Gold分母 | TP | FP | FN | Precision | Recall | F1 |\n|---|---:|---:|---:|---:|---:|---:|---:|\n'
for label,r in zip(labels,j['main_metrics']):
 table+=f"| {label} | {r['n_gold']} | {r['tp']} | {r['fp']} | {r['fn']} | {r['precision']:.2%} | {r['recall']:.2%} | {r['f1']:.2%} |\n"
s=s[:start]+'## 更新后的主结果\n\n'+table+'\nGLM Full原始预测3310行，TP 2277、FP 527、不评分506；三者相加等于3310。Gold 2685=TP 2277+FN 408。上一版活性F1 92.84%等放宽口径结果撤回，不可用于投稿。具体原因及历史判定流向见03_Audit/Precision异常原因与修正.md。\n\n六模型消融保留全部结果，包括table boost负增益，不根据更新后的测试结果重新选择主配置。\n'
p.write_text(s,encoding='utf-8')
lookup={(r['model'],r['arm']):r for r in a['results'] if r['task']=='activity_entry'}
full=lookup['glm-5.3-flash','full'];nt=lookup['glm-5.3-flash','no_table_boost']
p=O/'投稿前补充实验与剩余事项.md';s=p.read_text(encoding='utf-8')
s=s.replace('92.84%，No table boost为95.83%，Full减去No table boost为−2.99个百分点',f"{full['f1']:.2%}，No table boost为{nt['f1']:.2%}，Full减去No table boost为{100*(full['f1']-nt['f1']):.2f}个百分点")
s=s.replace('必须完成：现有指标和所有图表统一重汇总；','现有18种配置指标和14张图表已按V6严格口径统一重汇总。投稿前必须完成：')
p.write_text(s,encoding='utf-8')
report='''# Precision异常原因与修正（V6）

上一版由评价实现和口径变动造成Precision虚高，应撤回。核查未发现只用增量子集作为整个模型分母：原始预测UID均进入账本。实际问题是过度扩大不评分范围、允许部分片段联合恢复完整词条，以及按主指标分组后未充分识别复合记录中的其他端点。上述放宽使既有FP大量转成不评分或支持记录。

V6恢复历史完整词条判定，只对Gold修订影响的组更新匹配，并按用户确认将Gold内额外未匹配端点计FP。它是本次Gold冻结版本上的重评分，不是新算法带来的性能提升。

'''+protocol+'\n## GLM Full全量对账\n\n原始3310行全部纳入：2277 TP + 527 FP + 506 UNSCORED。Gold 2685行：2277 TP + 408 FN。\n\n| 原判定 | 新判定 | 原因 | 数量 |\n|---|---|---|---:|\n'
for r in a['transition_summary']:
 if r['model_arm']=='glm-5.3-flash__full':report+=f"| {r['old_status']} | {r['new_status']} | {r['reason']} | {r['count']} |\n"
report+='\n其中2249条未受影响TP和480条未受影响FP原样保留。全18种配置均检查原始UID集合一致、数量一致、未变更TP/FP判定一致。原来Gold外化合物的FP按用户先前规定转为不评分，与Gold内额外端点仍计FP相区别。\n\n## 六模型Full及消融差值\n\n| 模型 | TP | FP | FN | P | R | F1 | Full−No expert（百分点） | Full−No table boost（百分点） |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|\n'
for model in ['hy3','qwen3.5-plus','qwen3.5-flash','deepseek-v3.2','glm-5.3-flash','GPT-5.6-luna']:
 r=lookup[model,'full'];e=lookup[model,'no_expert'];t=lookup[model,'no_table_boost']
 report+=f"| {model} | {r['tp']} | {r['fp']} | {r['fn']} | {r['precision']:.2%} | {r['recall']:.2%} | {r['f1']:.2%} | {100*(r['f1']-e['f1']):.2f} | {100*(r['f1']-t['f1']):.2f} |\n"
report+='\n审计入口：Activity_changed_decisions.csv实际上包含全部预测的旧/新判定；Activity_legacy_transition_summary.csv为聚合流向。逐模型CSV中status保留历史判定，v6_status为当前判定，不能误用历史status重新汇总。兼容字段contradictory_prediction_rows在V6对应FP数量，不表示每行均经原文证实为矛盾。\n\n撤回版JSON仅存于retracted_v5审计目录，不应进入论文主结果。正文Figure 1–5及SI S01–S09已以当前数据重新输出PNG和同名CSV；Figure 6由用户处理，派发消融S10尚未运行。\n'
(O/'03_Audit/Precision异常原因与修正.md').write_text(report,encoding='utf-8')
(O/'03_Audit/retracted_v5/README.md').write_text('# 已撤回的V5评价\n\n此目录仅保留异常追溯材料。其放宽口径的活性、完整活性和联合指标不可用于投稿。使用根目录V6结果，详见../Precision异常原因与修正.md。\n',encoding='utf-8')
print(report[report.index('## 六模型Full'):])
