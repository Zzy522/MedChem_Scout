"""Real local pretrained inference. Inputs/output are this project; assets are reused read-only."""
from common import *
import argparse, random, gzip, types
os.environ.update(HF_HUB_OFFLINE='1',TOKENIZERS_PARALLELISM='false',WANDB_MODE='disabled',USE_TF='0',USE_FLAX='0',PYTHONDONTWRITEBYTECODE='1')
import numpy as np
import torch

def libinvent_loader():
    sys.path.insert(0,str(ASSETS/'repos/REINVENT4-main'))
    from reinvent.models.libinvent.models.model import DecoratorModel
    from reinvent.models.libinvent.models.dataset import Dataset
    from reinvent.chemistry.library_design import bond_maker, attachment_points
    data=torch.load(ASSETS/'assets/libinvent.prior',map_location='cpu',weights_only=False)
    model=DecoratorModel.create_from_dict(data,mode='inference',device=torch.device('cpu'))
    model.network._decoder._linear.register_forward_hook(lambda m,i,o:o/1.2)
    def generate(task,size,seed):
        scaffold=bond_maker.randomize_scaffold(Chem.MolFromSmiles(task['template']))
        scaffold=attachment_points.remove_attachment_point_numbers(scaffold)
        ds=Dataset([scaffold]*size,model.vocabulary.scaffold_vocabulary,model.vocabulary.scaffold_tokenizer)
        if len(ds)!=size:raise ValueError('Template not tokenizable')
        x,lens=ds.collate_fn([ds[i] for i in range(size)])
        with torch.inference_mode():scaffolds,decs,nlls=model.sample_decorations(x,lens)
        rows=[]
        for s,dec,nll in zip(scaffolds,decs,nlls):
            numbered=attachment_points.add_attachment_point_numbers(s,canonicalize=False)
            try:m=bond_maker.join_scaffolds_and_decorations(numbered,dec)
            except Exception:m=None
            rows.append({'raw':dec,'smiles':Chem.MolToSmiles(m) if m else None,'nll':float(nll)})
        return rows
    return generate,{'model':'LibINVENT','temperature':1.2,'device':'cpu','prior_sha256':digest(ASSETS/'assets/libinvent.prior')}

def genmol_loader():
    sys.modules['tensorboard.compat.notf']=types.ModuleType('tensorboard.compat.notf')
    sys.path.insert(0,str(ASSETS/'repos/genmol-main/src'))
    from safe.tokenizer import SAFETokenizer
    import genmol.utils.utils_data as ud
    def local_tokenizer():
        tk=SAFETokenizer.from_pretrained(str(ASSETS/'assets/safe_tokenizer')).get_pretrained();tk.add_tokens(['<','>']);return tk
    ud.get_tokenizer=local_tokenizer
    import genmol.model as gm
    gm.get_tokenizer=local_tokenizer
    import genmol.sampler as gs
    device='cuda' if torch.cuda.is_available() else 'cpu'
    def local_load(path):
        model=gm.GenMol.load_from_checkpoint(path,map_location='cpu',weights_only=False);model.eval()
        if model.ema:model.ema.copy_to(model.backbone.parameters());model.ema=None
        model.to(device)
        if device=='cuda':
            def forward(self,x,attention_mask=None):
                with torch.amp.autocast('cuda',dtype=torch.bfloat16):return self.backbone(x,attention_mask=attention_mask).logits.float()
            model.forward=types.MethodType(forward,model)
        return model
    gs.load_model_from_path=local_load
    sampler=gs.Sampler(str(ASSETS/'assets/model_v2.ckpt'))
    assert sampler.model.config.training.get('use_bracket_safe'), 'Require actual V2 weights'
    from genmol.utils.bracket_safe_converter import BracketSAFEConverter,bracketsafe2safe
    from genmol.utils.utils_chem import safe_to_smiles
    converter=BracketSAFEConverter(slicer=None)
    def generate(task,size,seed):
        prefix=converter.encoder(task['template'],allow_empty=True,canonical=False,randomize=True,seed=seed)+'.'
        x=sampler.model.tokenizer([prefix],return_tensors='pt',truncation=False)['input_ids']
        extra=(12,20,28,36)[seed%4] if task['site_count']>1 else (8,12,16,24)[seed%4]
        assert x.shape[1]+extra<=sampler.model.config.model.max_position_embeddings
        x=torch.cat([x[:,:-1].repeat(size,1),torch.full((size,extra),sampler.model.mask_index),x[:,-1:].repeat(size,1)],dim=1).to(device)
        with torch.inference_mode():
            steps=max(sampler.mdlm.get_num_steps_confidence(x),2);att=x!=sampler.pad_index
            for i in range(steps):x=sampler.mdlm.step_confidence(sampler.model(x,att),x,i,steps,1.5,2)
        if device=='cuda':torch.cuda.synchronize()
        rows=[]
        for raw in sampler.model.tokenizer.batch_decode(x,skip_special_tokens=True):
            try:decoded=safe_to_smiles(bracketsafe2safe(raw),fix=True)
            except Exception:decoded=None
            rows.append({'raw':raw,'smiles':decoded})
        return rows
    return generate,{'model':'GenMol V2','temperature':1.5,'randomness':2,'device':device,'precision':'bf16' if device=='cuda' else 'fp32','prior_sha256':digest(ASSETS/'assets/model_v2.ckpt')}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('model',choices=['libinvent','genmol']);ap.add_argument('--smoke',action='store_true');args=ap.parse_args()
    torch.set_num_threads(3)
    generate,config=libinvent_loader() if args.model=='libinvent' else genmol_loader()
    save(OUT/'trace'/f'{args.model}_runtime.json',{**config,'torch':torch.__version__,'python':sys.version})
    ts=tasks()
    for target in ['nlrp3','gspt1']:
        for method,want,offset in [('B1' if args.model=='libinvent' else 'B2',200,0),('B3',100,700000)]:
            dest=OUT/target/method;part=dest/f'{args.model}_part.json'
            allrows=[];stats=[]
            for task in [t for t in ts if t['target']==target]:
                seen={};counts=Counter();attempts=0;batchno=0;low=0;fragment_seen=set();start=time.perf_counter()
                # Each inference batch is immutable and resumable, including rejected proposals.
                while len(seen)<(2 if args.smoke else want) and attempts<(64 if args.smoke else 4000):
                    batchno+=1;seed=20261015+offset+(0 if args.model=='libinvent' else 90000)+task['ordinal']*1000+(0 if target=='nlrp3' else 10000)+batchno
                    bp=dest/'raw'/f'{args.model}_{task["id"]}_{batchno:03d}.json.gz'
                    if bp.exists():
                        with gzip.open(bp,'rt',encoding='utf-8') as f:batch=json.load(f)
                    else:
                        torch.manual_seed(seed);np.random.seed(seed);random.seed(seed)
                        size=8 if args.smoke else (64 if args.model=='libinvent' else 32)
                        try:raw=generate(task,size,seed)
                        except Exception as ex:
                            save(dest/'raw'/f'{args.model}_{task["id"]}_error.json',{'type':type(ex).__name__,'message':str(ex)[:600]});raise
                        batch={'seed':seed,'task_id':task['id'],'elapsed_seconds':None,'proposals':raw}
                        bp.parent.mkdir(parents=True,exist_ok=True)
                        with gzip.open(bp,'wt',encoding='utf-8') as f:json.dump(batch,f)
                    before=len(seen);new_frag=0
                    for i,r in enumerate(batch['proposals']):
                        attempts+=1;s,reason=validate(r['smiles'],task) if r.get('smiles') else (None,'invalid_decode_or_assembly');counts[reason]+=1
                        if s:
                            if s in seen:counts['duplicate_valid']+=1
                            else:
                                seen[s]=row(s,task,method,generator=args.model,batch=batchno,proposal_index=i,seed=seed)
                                if r['raw'] not in fragment_seen:new_frag+=1;fragment_seen.add(r['raw'])
                    yield_rate=(len(seen)-before)/len(batch['proposals']); frag_rate=new_frag/len(batch['proposals'])
                    low=low+1 if yield_rate<.1 and frag_rate<.1 else 0
                    emit({'model':args.model,'target':target,'method':method,'parent':task['name'],'unique':len(seen),'attempts':attempts})
                    save(dest/f'{args.model}_progress.json',{'task':task['name'],'unique':len(seen),'attempts':attempts,'batch':batchno})
                    if not args.smoke and len(seen)>=20 and low>=3:break
                selected=list(seen.values())[:(2 if args.smoke else want)];allrows.extend(selected)
                stats.append({'parent':task['name'],'unique_before_cap':len(seen),'accepted':len(selected),'attempts':attempts,'counts':dict(counts),'wall_seconds_this_invocation':round(time.perf_counter()-start,2),'stop':'target_reached' if len(seen)>=want else 'smoke' if args.smoke else 'saturation' if low>=3 else 'attempt_ceiling'})
                save(part,{'method':method,'target':target,'generator':args.model,'rows':allrows,'stats':stats,'smoke':args.smoke,'config':config})
            if method!='B3' and not args.smoke:save(pool_path(target,method),read(part))
    emit({'model':args.model,'complete':True,'smoke':args.smoke})
if __name__=='__main__':main()
