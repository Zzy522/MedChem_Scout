"""Add descriptive interpretation after frozen reviews, without altering decisions."""
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/fullkb_top15_20261016'
def main():
 paragraphs=[
 '本轮主要发现：四个靶点×分支比较中，F 的无名额推荐数在 R1、R2、R3 每轮均高于对应 F0。最清晰的例子是 GSPT1 活性分支：F 为 9/15/14，F0 为 3/3/4。这支持“当前初筛池中，F 更容易获得完整知识条件下的模型推荐”的描述性趋势，不能当作更高实测活性或因果收益的证明。',
 '稳定性并非 F 全面占优。GSPT1 活性分支的平均 Top15 Jaccard 为 F 0.541、F0 0.393；NLRP3 活性分支却为 F 0.337、F0 0.736。后者即使 R1/R2 无名额推荐为零，也能稳定选出同一批相对靠前的 15 个，说明“稳定排序”与“值得推荐”是不同问题。',
 '推荐门槛波动明显：R3 对 F/F0 均比 R1/R2 更宽松。三轮结果应并列报告，不挑选最有利一轮，也不将 1,200 条判断当作 1,200 次独立实验。Top15 中有 16–50 名以外的相对优先意义，但名额保留者不自动成为合成建议。',
 '引用抽查发现跨系列 SAR 外推、MD 依据及参考物测定值的适用边界；完整记录见 evidence_spotcheck.md。推荐/拒绝是模型判断，原始评审未被组织者改写或重新排名。'
 ]
 paragraphs[2]=paragraphs[2].replace('Top15 中有 16–50 名以外的相对优先意义','Top15 仅表示相对其余候选的优先级')
 p=OUT/'report.md';s=p.read_text(encoding='utf-8');mark='本轮主要发现：'
 if mark not in s:
  idx=s.index('\n\n| 靶点');s=s[:idx]+'\n\n'+'\n\n'.join(paragraphs)+s[idx:];p.write_text(s,encoding='utf-8')
 p=OUT/'index.html';s=p.read_text(encoding='utf-8')
 if mark not in s:s=s.replace('<div class="scroll">',''.join('<p>'+x+'</p>' for x in paragraphs)+'<div class="scroll">',1);p.write_text(s,encoding='utf-8')
 for p in [ROOT/'scripts/design_benchmark/fullkb_top15_template.html',OUT/'selection_review.html']:
  s=p.read_text(encoding='utf-8')
  if 'evidence_spotcheck.md' not in s:s=s.replace('<a href="index.html">报告与稳定性图</a>','<a href="index.html">报告与稳定性图</a> · <a href="evidence_spotcheck.md">结构与证据抽查提示</a>');p.write_text(s,encoding='utf-8')
 print('Interpretation and spotcheck links added. Frozen reviews unchanged.')
if __name__=='__main__':main()
