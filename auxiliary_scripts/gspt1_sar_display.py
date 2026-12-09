"""Optional evidence-assessment display; never removes audit data."""
import html
import json
import re
from pathlib import Path


def configure_assessment_display(output):
    path=output/'gspt1_sar_report.html'
    page=path.read_text(encoding='utf-8')
    if 'id="assessment-toggle"' in page:
        return
    data=json.loads((output/'sar_evidence.json').read_text(encoding='utf-8'))
    # Wrap precise generated text, leaving adjacent source references visible.
    limitations=sorted({html.escape(p['limitations']) for p in data['pairs']},key=len,reverse=True)
    if limitations:
        pattern='|'.join(re.escape(s) for s in limitations)
        page=re.sub(pattern,lambda m:'<span class="assessment">'+m[0]+'</span>',page)
    page=re.sub(r'反向趋势记录：[^<]*',lambda m:'<span class="assessment">'+m[0]+'</span>',page)
    page=page.replace('建议性质：待验证假设；当前无较高置信度结论。','建议性质：待验证假设。<span class="assessment">当前无较高置信度结论。</span>')
    page=page.replace('证据不足：先对本页已有分子','<span class="assessment">证据不足：</span>先对本页已有分子')
    page=page.replace('条件缺失限制了因果归因，重复观测及疑似重复样本不能增加独立证据强度。','<span class="assessment">条件缺失限制了因果归因，重复观测及疑似重复样本不能增加独立证据强度。</span>')
    page=page.replace(' 当前没有满足局部变化筛选的同母核支持对，无法建立母核内优化趋势。',' 当前暂无母核内比较路径。')
    css='''
body:not(.show-assessment) .assessment,
body:not(.show-assessment) .badge,
body:not(.show-assessment) #status,
body:not(.show-assessment) .intro,
body:not(.show-assessment) #sar th:nth-child(4),
body:not(.show-assessment) #sar td:nth-child(4),
body:not(.show-assessment) .scaffold-page table th:nth-child(4),
body:not(.show-assessment) .scaffold-page table td:nth-child(4){display:none}
#assessment-toolbar{padding:12px 0;display:flex;gap:12px;align-items:center;flex-wrap:wrap}
#assessment-toggle[aria-pressed="true"]{background:#183747;color:white}
'''
    page=page.replace('</style>',css+'</style>',1)
    toolbar='''<div id="assessment-toolbar"><button type="button" id="assessment-toggle" aria-pressed="false">显示证据评估</button><small>来源记录始终可见；优化建议为待验证假设。</small></div>'''
    page=page.replace('</h1>','</h1>'+toolbar,1)
    script='''<script>
const assessmentToggle=document.getElementById('assessment-toggle');
assessmentToggle.addEventListener('click',()=>{
 const enabled=document.body.classList.toggle('show-assessment');
 assessmentToggle.setAttribute('aria-pressed',String(enabled));
 assessmentToggle.textContent=enabled?'隐藏证据评估':'显示证据评估';
 if(!enabled){document.getElementById('status').value='';filter();}
});
</script>'''
    page=page.replace('</html>',script+'</html>')
    path.write_text(page,encoding='utf-8')


if __name__=='__main__':
    configure_assessment_display(Path('outputs/gspt1_sar'))
