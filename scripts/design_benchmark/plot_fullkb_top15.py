import json,os
from pathlib import Path
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/fullkb_top15_20261016'
def main():
 stats=sorted(json.loads((OUT/'stability_summary.json').read_text(encoding='utf-8')),key=lambda r:(r['target'],r['branch'],r['method']))
 pairs=json.loads((OUT/'pairwise_stability.json').read_text(encoding='utf-8'));fd=OUT/'figures';fd.mkdir(exist_ok=True)
 labels=[f"{r['target'].upper()} / {r['method']} / {r['branch']}" for r in stats]
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42})
 for key,title,limits,cmap in [('top15_jaccard','Fixed Top15 selection stability',(0,1),'YlGnBu'),('rank_spearman_all50','Priority rank correlation across all 50 candidates',(-1,1),'RdBu')]:
  arr=np.array([[next(p[key] for p in pairs if p['pool_id']==r['pool_id'] and p['reviewer_a']==a and p['reviewer_b']==b) for a,b in [('R1','R2'),('R1','R3'),('R2','R3')]] for r in stats])
  fig,ax=plt.subplots(figsize=(10,7));im=ax.imshow(arr,vmin=limits[0],vmax=limits[1],cmap=cmap,aspect='auto');ax.set_yticks(range(8),labels);ax.set_xticks(range(3),['R1 vs R2','R1 vs R3','R2 vs R3']);ax.set_title(title)
  for i in range(8):
   for j in range(3):ax.text(j,i,f'{arr[i,j]:.2f}',ha='center',va='center',color='white' if (arr[i,j]>.55 or key.startswith('rank') and arr[i,j]<-.55) else '#173c40')
  fig.colorbar(im,ax=ax,label='Jaccard' if key.startswith('top') else 'Spearman rho');fig.text(.02,.015,'Same frozen pools, independent review contexts. No new generation or biological validation.',fontsize=9);fig.tight_layout(rect=(0,.04,1,1))
  for ext in ['png','pdf']:fig.savefig(fd/f'{key}.{ext}',dpi=170,facecolor='white')
  plt.close(fig)
 fig,axes=plt.subplots(1,2,figsize=(15,7),sharey=True);y=np.arange(8)
 for j,(suffix,title,xmax) in enumerate([('_unconstrained','Recommended without a quota (out of 50)',50),('_top15_recommended','Still recommended within fixed Top15',15)]):
  ax=axes[j]
  for i,rid in enumerate(['R1','R2','R3']):
   vv=[r[rid+suffix] for r in stats];bars=ax.barh(y+(i-1)*.23,vv,height=.21,label=rid,color=['#155f60','#579c8e','#b1d3aa'][i]);ax.bar_label(bars,padding=3,fontsize=9)
  ax.set_xlim(0,xmax+3);ax.set_title(title);ax.set_xlabel('Number of pool memberships');ax.spines[['top','right']].set_visible(False)
 axes[0].set_yticks(y,labels);axes[0].invert_yaxis();axes[1].legend(loc='lower right');fig.suptitle('Fixed Top15 selection and no-quota recommendation',fontsize=14);fig.tight_layout()
 for ext in ['png','pdf']:fig.savefig(fd/f'unconstrained_recommendation.{ext}',dpi=170,facecolor='white')
 plt.close(fig)
 p=OUT/'index.html';s=p.read_text(encoding='utf-8');s=s.replace('<div id="figures"></div>','<section id="figures"><h2>稳定性与无名额推荐</h2>'+''.join('<img src="figures/'+name+'.png" alt="'+label+'">' for name,label in [('top15_jaccard','Top15重合度'),('unconstrained_recommendation','无名额推荐数'),('rank_spearman_all50','全部50名的排序相关')])+'</section>');p.write_text(s,encoding='utf-8');print('Six figure files saved.')
if __name__=='__main__':main()
