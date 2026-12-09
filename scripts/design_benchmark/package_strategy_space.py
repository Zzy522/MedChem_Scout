"""Finalize the non-blinded visualization bundle after numerical and UI QA."""
import sys,json,zipfile,shutil,hashlib
from pathlib import Path
import numpy,rdkit,sklearn,matplotlib,scipy
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/design_evaluation_20261016/strategy_and_space'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def main():
    protocol=read(OUT/'embedding_protocol.json');validation=read(OUT/'validation.json');qa=read(OUT/'html_validation.json');sources=read(OUT/'source_hashes.json')
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in sources.items())
    assert validation['finite_coordinates'] and qa['passed']>=12
    validation['figure_files']=len(list((OUT/'figures').glob('*')))
    validation['overlay_views']=24 if (OUT/'overlay_counts.json').exists() else 0
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2),encoding='utf-8')
    env={'python':sys.version,'executable':sys.executable,'rdkit':rdkit.__version__,'numpy':numpy.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__,'matplotlib':matplotlib.__version__}
    (OUT/'environment.json').write_text(json.dumps(env,indent=2),encoding='utf-8')
    rep=OUT/'reproducibility';rep.mkdir(exist_ok=True)
    for name in ['visualize_evaluation.py','add_space_overlay.py','chemical_space_template.html','blind_review_template.html','qa_strategy_space.cjs','package_strategy_space.py','common.py']:
        shutil.copyfile(ROOT/'scripts/design_benchmark'/name,rep/name)
    (rep/'README.txt').write_text('执行入口位于项目 scripts/design_benchmark/visualize_evaluation.py，使用 .runtime/chem_viz/Scripts/python.exe。它读取既有设计结果和既有盲评抽样，只写 strategy_and_space 子目录；不会修改原盲评。复现时先运行该 Python 脚本，再运行 add_space_overlay.py 添加叠加图与标注，再运行 node scripts/design_benchmark/qa_strategy_space.cjs，最后运行 package_strategy_space.py。仅更新叠加图时直接运行 add_space_overlay.py，不重算降维。为保留后续人工评分，建议先另存现有非盲评页再重新生成。脚本归档依赖原项目目录布局；重现协议、版本和输入哈希见对应 JSON。\n',encoding='utf-8')
    (OUT/'README.txt').write_text('本包属于非盲评材料，包含路线信息。\n\n1. chemical_space.html：交互化学空间图；切换靶点、路线、PCA/t-SNE 和筛选阶段。\n2. review_by_strategy.html：同一组专家评审结构，按路线与抽样分组查看。与原盲评评分分开保存。\n3. interpretation.md：指标解释、A/F 骨架审计和 C/D/E/F 的收益与局限。\n4. figures/：20 张独立图，每张有 PNG 与 PDF，共 40 个图文件。\n5. *_coordinates、space_memberships、stage_counts：可复核坐标和筛选归属。\n\n解压后打开 HTML，保留目录结构。不要将本包发送给尚未完成正式盲评的专家；正式盲评使用上级目录 expert_review_public.zip。原始库及盲评文件未修改。\n',encoding='utf-8')
    readme=(OUT/'README.txt').read_text(encoding='utf-8').replace('20 张独立图，每张有 PNG 与 PDF，共 40 个图文件。',f"{validation['figure_files']//2} 张独立图，每张有 PNG 与 PDF，共 {validation['figure_files']} 个图文件。其中含八路线叠加图，可在 HTML 中勾选路线显示。")
    (OUT/'README.txt').write_text(readme+'\nF0_comparison_plan.md 为尚未执行的对照计划；本包未包含新生成的 F0。\n',encoding='utf-8')
    report=(OUT/'interpretation.md').read_text(encoding='utf-8').split('\n## 本次降维的实际信息保留程度')[0]
    (OUT/'interpretation.md').write_text(report,encoding='utf-8')
    with (OUT/'interpretation.md').open('a',encoding='utf-8') as f:
        f.write('\n## 本次降维的实际信息保留程度\n\n')
        for target,p in protocol['targets'].items():
            f.write(f"- {target.upper()}：联合拟合 {p['joint_unique_n']} 个去重结构；PCA 两轴共保留 {100*sum(p['pca_explained_variance_ratio']):.1f}% 指纹方差。t-SNE / PCA 的 15 近邻保留率分别为 {100*p['knn15_recall_vs_Tanimoto']['tSNE']:.1f}% / {100*p['knn15_recall_vs_Tanimoto']['PCA']:.1f}%。这些是投影信息损失指标，不是分子质量评分。\n")
        f.write('\n图像已检查结构示例和两靶点的代表性散点图，页面通过 JavaScript 与 DOM/canvas 模拟运行检查；未声称完成实际浏览器渲染检查。\n')
    bundle=OUT.parent/'strategy_and_space_nonblind.zip'
    with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    print(json.dumps({'bundle':str(bundle),'bytes':bundle.stat().st_size,'source_files_unchanged':len(sources),'plots':validation['figure_files'],'html_checks':qa['passed'],'targets':protocol['targets']},ensure_ascii=False))
if __name__=='__main__':main()
