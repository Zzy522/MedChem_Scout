"""Scientific descriptive plots of independent selection, never potency estimates."""
import os,json
os.environ.setdefault('MPLBACKEND','Agg')
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/independent_selection_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def main():
    stats=sorted(read(OUT/'stability_summary.json'),key=lambda r:(r['target'],r['method'],r['branch']));pairs=read(OUT/'pairwise_stability.json')
    figdir=OUT/'figures';figdir.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42})
    arr=np.full((8,3),np.nan);labels=[]
    for i,r in enumerate(stats):
        labels.append(f"{r['target'].upper()} / {r['method']} / {r['branch']}\nSelected: {r['R1']} / {r['R2']} / {r['R3']}")
        for j,(a,b) in enumerate([('R1','R2'),('R1','R3'),('R2','R3')]):
            v=next(x for x in pairs if x['pool_id']==r['pool_id'] and x['reviewer_a']==a and x['reviewer_b']==b)['jaccard'];arr[i,j]=v if v is not None else np.nan
    fig,ax=plt.subplots(figsize=(10,8));im=ax.imshow(arr,cmap='YlGnBu',vmin=0,vmax=1,aspect='auto');ax.set_yticks(range(8),labels);ax.set_xticks(range(3),['R1 vs R2','R1 vs R3','R2 vs R3'])
    for i in range(8):
        for j in range(3):ax.text(j,i,f'{arr[i,j]:.2f}' if np.isfinite(arr[i,j]) else 'NA',ha='center',va='center',color='white' if arr[i,j]>.55 else '#152f39')
    fig.colorbar(im,ax=ax,label='Jaccard = intersection / union');ax.set_title('Independent Agent selection: pairwise stability')
    fig.text(.02,.015,'Three review contexts of fixed pools; not independent generation runs. Stability is not biological validity.',fontsize=9);fig.tight_layout(rect=(0,.04,1,1))
    for ext in ['png','pdf']:fig.savefig(figdir/f'pairwise_stability.{ext}',dpi=170,facecolor='white')
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(11,6));left=np.zeros(8);colors=['#e1e5e8','#a7c9cb','#4e9894','#155c58']
    for n in range(4):
        v=np.array([r['frequency_'+str(n)] for r in stats]);ax.barh(range(8),v,left=left,color=colors[n],label=f'{n}/3 selections')
        for i,x in enumerate(v):
            if x:ax.text(left[i]+x/2,i,str(x),ha='center',va='center',color='white' if n>=2 else '#233b3b')
        left+=v
    ax.set_yticks(range(8),[f"{r['target'].upper()} / {r['method']} / {r['branch']}" for r in stats]);ax.invert_yaxis();ax.set_xlim(0,50);ax.set_xlabel('Candidates within each fixed initial pool (n=50)');ax.set_title('Selection frequency across three independent contexts');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.12),ncol=4,frameon=False);ax.spines[['top','right']].set_visible(False);fig.tight_layout()
    for ext in ['png','pdf']:fig.savefig(figdir/f'selection_frequency.{ext}',dpi=170,facecolor='white')
    plt.close(fig)
    p=OUT/'index.html';s=p.read_text(encoding='utf-8');s=s.replace('</html>','<h2>三轮名单稳定性</h2><p>高重合不等于正确；先同时看入选数量、分歧及证据。</p><img src="figures/pairwise_stability.png" alt="两两名单重合" style="max-width:100%"><img src="figures/selection_frequency.png" alt="0/3到3/3入选频次" style="max-width:100%"></html>');p.write_text(s,encoding='utf-8')
    print('Four stability figure files saved')
if __name__=='__main__':main()
