"""Publication figures and exact CSV figure inputs; no external service calls."""
import csv
from collections import Counter
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from audit_benchmark_release import OUT, read, write

FIG=OUT/'figures'
GROUPS=['EJMCAgonist','EJMCDegrader','EJMCInhibitor','JMCAgonist','JMCDegrader','JMCInhibitor']
TYPES=['AGONIST','DEGRADER','INHIBITOR']
STAGES=list('ABCDE')
BLUE='#0072B2'; ORANGE='#D55E00'; GREEN='#009E73'; GREY='#777777'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
    'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.titlesize':11,
    'axes.labelsize':10,'legend.frameon':False,'savefig.dpi':300})


def select(path,**filters):
    return [r for r in read(OUT/path) if all(r.get(k)==v for k,v in filters.items())]


def save(fig,name,data):
    FIG.mkdir(parents=True,exist_ok=True)
    write(FIG/(name+'_source.csv'),data)
    for fmt in ['png','pdf','svg']:fig.savefig(FIG/(name+'.'+fmt),bbox_inches='tight')
    plt.close(fig)


def f(row,key):return float(row[key]) if row.get(key) else float('nan')


def main():
    base={'alignment':'primary_id','policy':'P1','equivalence':'stereo_sensitive','split':'test'}
    structure=select('structure/summary_metrics.csv',**base)
    fig,axs=plt.subplots(2,3,figsize=(11,6.2),sharex=True,sharey=True)
    source=[]
    for ax,group in zip(axs.flat,GROUPS):
        rr=[next(r for r in structure if r['scope_level']=='dataset' and r['scope_key']==group and r['stage']==stage) for stage in STAGES]
        rr=[{**r,'nonempty_coverage':int(r['n_pred_scored'])/int(r['n_gold'])} for r in rr]
        source+=rr
        ax.plot(STAGES,[100*r['nonempty_coverage'] for r in rr],'o--',c=GREY,label='Nonempty structure')
        ax.plot(STAGES,[100*f(r,'recall') for r in rr],'o-',c=BLUE,label='Gold-correct structure')
        ax.set_title(group.replace('EJMC','EJMC ').replace('JMCA','JMC A').replace('JMCD','JMC D').replace('JMCI','JMC I'))
        ax.text(.03,.05,f"8 papers; Gold n={rr[0]['n_gold']}",transform=ax.transAxes,fontsize=9)
        ax.set_ylim(0,104);ax.set_yticks([0,25,50,75,100]);ax.grid(axis='y',alpha=.18)
    for ax in axs[:,0]:ax.set_ylabel('Coverage of fixed Gold (%)')
    for ax in axs[1,:]:ax.set_xlabel('Checkpoint')
    axs[0,0].legend(fontsize=8,loc='lower right')
    fig.suptitle('Test set: stage-wise structure coverage',y=1.01)
    fig.tight_layout()
    save(fig,'Fig1_CP_trajectories',source)

    rr=select('cp/contribution_summary.csv',split='test',scope_level='overall',policy='P1',equivalence='stereo_sensitive')
    order=['A->B','B->C','C->D','D->E','E->Final']
    rr=sorted(rr,key=lambda r:order.index(r['transition']))
    fig,ax=plt.subplots(figsize=(9,4.4));x=np.arange(len(rr))
    fill=np.array([int(r['correct_fill']) for r in rr]);repair=np.array([int(r['corrected_error']) for r in rr])
    loss=-np.array([int(r['introduced_error'])+int(r['correct_to_missing']) for r in rr])
    ax.bar(x,fill,color=BLUE,label='Missing to correct')
    ax.bar(x,repair,bottom=fill,color=GREEN,label='Incorrect to correct')
    ax.bar(x,loss,color=ORANGE,label='Loss of a correct structure')
    net=[int(r['net_correct_gain']) for r in rr];ax.scatter(x,net,marker='D',c='black',s=27,label='Net correct gain',zorder=3)
    for xx,n,total in zip(x,net,fill+repair):ax.text(xx,total+5,f'net {n:+}',ha='center',fontsize=9)
    for xx,n in zip(x,loss):
        if n:ax.text(xx,n-3,f'{n} correct lost',ha='center',va='top',fontsize=8,color=ORANGE)
    ax.axhline(0,c='black',lw=.7);ax.set_xticks(x,['A → B\nRepair','B → C\nMerge/rematch','C → D\nCSV override','D → E\nBackfill','E → Final\nExport audit'])
    ax.set_ylabel('Change in Gold-correct entities');ax.set_ylim(-12,max(fill+repair)*1.26)
    ax.set_title('Sequential stage contributions (not independent ablations)')
    ax.legend(loc='upper left',fontsize=8);fig.tight_layout()
    save(fig,'Fig2_module_contribution',rr)

    changes=select('cp/CP_D_changes.csv',split='test',equivalence='stereo_sensitive')
    outcomes=['correct_fill','corrected_error','introduced_error','still_wrong','wrong_fill','correct_to_missing','wrong_to_missing','remained_correct']
    labels=['Missing → correct','Wrong → correct','Correct → wrong','Wrong → wrong','Missing → wrong','Correct → missing','Wrong → missing','Equivalent/correct change']
    colors=[BLUE,GREEN,ORANGE,'#CC79A7','#E69F00','#A50026',GREY,'#56B4E9']
    fig,ax=plt.subplots(figsize=(10,4.9));bottom=np.zeros(6);src=[]
    for key,label,col in zip(outcomes,labels,colors):
        vals=[sum(r['dataset']==group and r['outcome']==key for r in changes) for group in GROUPS]
        src.extend({'dataset':group,'split':'test','equivalence':'stereo_sensitive','transition':'C->D','outcome':key,'changed_entities':n} for group,n in zip(GROUPS,vals))
        if sum(vals):
            ax.bar(np.arange(6),vals,bottom=bottom,label=label,color=col)
            for i,n in enumerate(vals):
                if n:ax.text(i,bottom[i]+n/2,str(n),ha='center',va='center',color='white',fontsize=9)
        bottom+=vals
    for i,n in enumerate(bottom):ax.text(i,n+2,f'n={int(n)}',ha='center',fontsize=9)
    ax.set_xticks(range(6),['EJMC\nAgonist','EJMC\nDegrader','EJMC\nInhibitor','JMC\nAgonist','JMC\nDegrader','JMC\nInhibitor'])
    ax.set_ylabel('Entities with changed canonical structure');ax.set_title('CP-D: correctness of CSV-induced structural changes')
    ax.set_ylim(0,max(bottom)*1.22);ax.legend(fontsize=8);fig.tight_layout()
    save(fig,'Fig3_CP_D_outcomes',src)
    write(FIG/'Fig3_CP_D_entity_source.csv',changes)

    act=select('activity/summary_metrics.csv',split='test')
    panels=[('Structure (Final)',[r for r in structure if r['stage']=='Final']),
            ('Activity entries',[r for r in act if r['task']=='activity_entry']),
            ('Complete activity compounds',[r for r in act if r['task']=='activity_compound'])]
    fig,axs=plt.subplots(1,3,figsize=(11,3.8),sharey=True);src=[]
    for ax,(title,table) in zip(axs,panels):
        for journal,color in [('EJMC',BLUE),('JMC',ORANGE)]:
            rr=[next(r for r in table if r['scope_level']=='dataset' and r['scope_key']==journal+t.title()) for t in TYPES]
            for r in rr:src.append({'panel':title,**r})
            y=np.array([f(r,'f1')*100 for r in rr]);lo=np.array([f(r,'f1_ci95_low')*100 for r in rr]);hi=np.array([f(r,'f1_ci95_high')*100 for r in rr])
            ax.errorbar(np.arange(3),y,yerr=[np.maximum(0,y-lo),np.maximum(0,hi-y)],marker='o',c=color,label=journal,capsize=3)
        ax.set_xticks(range(3),['Agonist','Degrader','Inhibitor'],rotation=15);ax.set_title(title);ax.grid(axis='y',alpha=.2)
    lower=max(0,np.floor(min(100*f(r,'f1_ci95_low') for r in src)/10)*10-2)
    for ax in axs:ax.set_ylim(lower,103)
    axs[0].set_ylabel('Micro-F1 (%)');axs[-1].legend(loc='lower right')
    fig.suptitle('Journal × article type: descriptive comparison (8 papers per cell)',y=1.01);fig.tight_layout()
    save(fig,'Fig4_journal_type_comparison',src)

    rr=select('harness/summary_metrics.csv',split='test',scope_level='overall',policy='P1',equivalence='stereo_sensitive',gold_scope='author_gold')
    tiers=['High only','Medium only','High + Medium','Tentative (review)'];rr=sorted(rr,key=lambda r:tiers.index(r['acceptance_tier']))
    fig,axs=plt.subplots(1,2,figsize=(10,4.2));ax=axs[0]
    lower=min(100*f(r,'precision_binomial_ci95_low') for r in rr)-.45
    for i,r in enumerate(rr):
        y=f(r,'precision')*100;lo=f(r,'precision_binomial_ci95_low')*100;hi=f(r,'precision_binomial_ci95_high')*100
        ax.errorbar(i,y,yerr=[[y-lo],[hi-y]],fmt='o',capsize=4,c=BLUE if i!=3 else ORANGE)
        ax.text(i,lower+.12,f"{r['tp']}/{r['n_pred_scored']}",ha='center',fontsize=9)
    ax.set_xticks(range(4),['High','Medium','High +\nMedium','Tentative']);ax.set_ylabel('Correct among accepted (%)');ax.set_ylim(lower,100.3)
    ax.set_title('Tier accuracy; exact binomial 95% CI')
    ax=axs[1]
    cumulative=[rr[0],rr[2]]
    ax.plot([100*f(r,'decision_coverage') for r in cumulative],[100*f(r,'risk') for r in cumulative],'-',c=BLUE)
    for i,r in enumerate(rr):
        x=100*f(r,'decision_coverage');y=100*f(r,'risk')
        ax.scatter(x,y,c=BLUE if i in [0,2] else ORANGE,marker='o' if i in [0,2] else 'D')
        ax.annotate(['High','Medium alone','High + Medium','Tentative alone'][i],(x,y),xytext=(0,9 if i!=1 else -17),textcoords='offset points',ha='center',fontsize=8)
    ax.set_xlim(0,100);ax.set_ylim(-.1,.48);ax.set_xlabel('Coverage of Gold-matched candidates (%)');ax.set_ylabel('Observed error rate (%)');ax.set_title('Structure-only risk–coverage')
    fig.suptitle('Conditional on scorable, primary-ID-matched Gold; not all emitted candidates',fontsize=10,y=1.01)
    fig.tight_layout();save(fig,'Fig5_structure_harness',rr)

    joint=select('joint/summary_metrics.csv',split='test',scope_level='overall',equivalence='stereo_sensitive')
    core=[('Structure',next(r for r in structure if r['stage']=='Final' and r['scope_level']=='overall')),
          ('Activity\nentry',next(r for r in act if r['task']=='activity_entry' and r['scope_level']=='overall')),
          ('Activity\ncompound',next(r for r in act if r['task']=='activity_compound' and r['scope_level']=='overall')),
          ('Joint\ncomplete',joint[0])]
    fig,ax=plt.subplots(figsize=(9,4.5));src=[]
    for j,(metric,col) in enumerate([('precision',BLUE),('recall',ORANGE),('f1',GREEN)]):
        y=np.array([100*f(r,metric) for _,r in core]);lo=np.array([100*f(r,metric+'_ci95_low') for _,r in core]);hi=np.array([100*f(r,metric+'_ci95_high') for _,r in core]);x=np.arange(4)+(j-1)*.23
        ax.bar(x,y,width=.21,color=col,label=metric.capitalize(),yerr=[np.maximum(0,y-lo),np.maximum(0,hi-y)],capsize=2)
        for xx,yy,hh in zip(x,y,hi):ax.text(xx,max(yy,hh)+1,f'{yy:.1f}',ha='center',fontsize=8)
    src=[{'task_label':name.replace('\n',' '),**r} for name,r in core]
    ax.set_xticks(range(4),[name for name,_ in core]);ax.set_ylim(0,110);ax.set_ylabel('Score (%)');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.15),ncol=3);ax.set_title('48-paper test set: extraction at four evaluation levels')
    fig.tight_layout();save(fig,'Fig6_core_scores',src)
    print('SAVED: 6 figures × PNG/PDF/SVG, plus exact source CSVs')


if __name__=='__main__':main()
