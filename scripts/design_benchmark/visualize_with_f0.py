"""Fit a separately versioned nine-route space without changing old coordinates."""
from pathlib import Path
import visualize_evaluation as v
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'outputs/design_F0_20261016'
v.SRC=RUN/'integrated';v.EV=RUN/'evaluation';v.OUT=v.EV/'strategy_and_space'
v.METHODS=['A','B1','B2','B3','C','D','E','F','F0'];v.COLORS.append('#a5642a')
if __name__=='__main__':
    v.main()
    import add_space_overlay as a
    a.OUT=v.OUT;a.NAMES['F0']='无额外项目知识开放设计';a.DESC['F0']='独立新上下文读取匿名起点与通用工具，自行设计开放框架与片段，再由程序扩增。生成阶段不访问项目精品库。';a.EN['F0']='No-project-KB open-framework Agent design'
    a.main()
    # Template was inherited from the old eight-route view; update visible controls and labels only in the new artifact.
    import json
    p=v.OUT/'chemical_space.html';text=p.read_text(encoding='utf-8')
    oldnames=text.split('const ROUTE_NAMES=',1)[1].split(';let overlayMethods',1)[0]
    text=text.replace(oldnames,'{},ROUTE_DESC={}'.format(json.dumps(a.NAMES,ensure_ascii=False),json.dumps(a.DESC,ensure_ascii=False)))
    text=text.replace('八条路线','九条路线').replace('八路线','九路线').replace('<option selected>F</option>','<option selected>F</option><option>F0</option>')
    text=text.replace('全知识复筛可从初筛两分支的并集中重新分配','全知识复筛在对应初筛分支内选择').replace('C/D/E/F 均为','C/D/E/F/F0 均为')
    text=text.replace('<h1>化学空间：路线比较与筛选过程</h1>','<h1>化学空间：九路线（新增 F0）</h1><p>本页为含 F0 的新拟合版本，不能与旧图直接比较坐标。F0/F 是历史对照，原有八路线结果保留。</p>')
    p.write_text(text,encoding='utf-8')
    check=v.read(v.OUT/'validation.json');check.update(figure_files=len(list((v.OUT/'figures').glob('*'))),routes=9,overlay_views=24);v.write(v.OUT/'validation.json',check)
