"""Ingest frozen, independently designed F0 outputs; reuse historical chemistry rules."""
import sys,json,hashlib,shutil,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'outputs/design_F0_20261016';OLD=ROOT/'outputs/design_expansion_20261016';NEW=RUN/'integrated';ISO=ROOT/'.runtime/f0_isolated'
METHODS=['A','B1','B2','B3','C','D','E','F','F0'];TARGETS=['nlrp3','gspt1']
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,d):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ingest():
    mapping=read(RUN/'private/parent_mapping.json');sources=read(RUN/'historical_source_hashes.json')
    assert all(sha(Path(p))==h for p,h in sources.items())
    if not (NEW/'inputs').exists():shutil.copytree(OLD/'inputs',NEW/'inputs')
    frozen={}
    for target in TARGETS:
        for method in METHODS[:-1]:
            if not (NEW/target/method).exists():shutil.copytree(OLD/target/method,NEW/target/method)
        p=ISO/'output'/target/'generation.json';g=read(p);frozen[str(p)]=sha(p)
        assert g['knowledge_free_output_frozen'];assert len({r['smiles'] for r in g['rows']})==len(g['rows'])
        assert g['stats']['raw_attempts']<=g['stats']['attempt_cap']
        for r in g['rows']:
            original=r['parent_id'];r['anonymous_parent_id']=original;r['parent_id']=mapping[original]['original_parent_id'];r['parent_name']=mapping[original]['original_parent_name']
        write(NEW/target/'F0/generation.json',g)
        shutil.copytree(ISO/'output'/target/'design_trace',NEW/target/'F0/design_trace',dirs_exist_ok=True)
        for name in [f'{target}_families.json',f'{target}_input.json',f'{target}_access_log.json',f'{target}_design_summary.md']:
            p=ISO/name
            if p.exists():shutil.copy2(p,RUN/'private'/name);frozen[str(p)]=sha(p)
    write(RUN/'frozen_F0_generation_hashes.json',frozen)
    status=read(RUN/'status.json');status.update(generation='completed_and_frozen',reason=None,F0_molecule_count=sum(len(read(NEW/t/'F0/generation.json')['rows']) for t in TARGETS));write(RUN/'status.json',status)
def screen_and_export():
    import expanded_finish as ef
    import expanded_design as ed
    import common,screen,direct_review,report
    names={**ed.NAMES,'F0':'F0 无额外项目知识开放设计＋本地展开'}
    for mod in [ef,ed,common,screen,direct_review,report]:mod.OUT=NEW;mod.NAMES=names;mod.METHODS=['F0']
    ef.TS={t['id']:t for t in common.tasks()}
    # F0 is open-framework, so the former fixed-core mask is not an eligibility rule.
    screen.validate=lambda s,t:(common.canonical(s),'valid')
    screen.POLICY['initial_shortlist_cap']='all numeric-pass candidates'
    screen.calculate_all(reuse_existing=True)
    for target in TARGETS:
        rs=read(NEW/target/'F0/calculated.json')
        for r in rs:r['activity_prescore']=r['desirability_heuristic']
        write(NEW/target/'F0/calculated.json',rs);write(NEW/target/'F0/initial_review_candidates.json',[r for r in rs if r['numeric_filter_pass']])
    ef.reviews()
    for mod in [ef,ed,common,screen,direct_review,report]:mod.METHODS=METHODS
    ef.package_report()
    # All historical generation and selected molecules remain byte-for-byte frozen.
    checks=[]
    for target in TARGETS:
        for method in METHODS[:-1]:
            for file in ['generation.json','calculated.json','initial_results.json','full_results.json']:
                assert sha(NEW/target/method/file)==sha(OLD/target/method/file);checks.append(f'{target}/{method}/{file}')
    p=NEW/'library_review.html';s=p.read_text(encoding='utf-8').replace('16 个','18 个').replace('16个','18个').replace('C/D/E/F 为 Agent','C/D/E/F/F0 为 Agent')
    s=s.replace('</header>','<p>新增 F0：独立上下文仅提供匿名起点及通用工具；冻结输出后统一计算与证据规则筛选。历史 F 未重生成。历史预算、知识排除时点和设计族不同，属于探索性对照。当前筛选是 Agent 制定规则，不是三次独立 LLM 复筛。</p></header>',1);p.write_text(s,encoding='utf-8')
    write(RUN/'historical_reuse_validation.json',{'unchanged':len(checks),'checks':checks})
    write(RUN/'status.json',{'generation':'completed','screening':'completed','comparison':'pending','external_llm_calls':0,'F0_molecule_count':sum(len(read(NEW/t/'F0/generation.json')['rows']) for t in TARGETS)})
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['ingest','screen']);a=ap.parse_args();ingest() if a.phase=='ingest' else screen_and_export()
