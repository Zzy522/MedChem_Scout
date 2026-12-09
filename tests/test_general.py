import json,tempfile,unittest,zipfile,sqlite3
from pathlib import Path
from unittest.mock import patch
from medchem_scout.core.evidence import contains_label,value_issue
from medchem_scout.core.checkpoints import Checkpoints,read_json,atomic_json,file_hash,RunLock
from medchem_scout.molglue.compound_csv import identity_key,read_compounds
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.profile import load_profile
from medchem_scout.general.profiles import template,validate
from medchem_scout.general.service import GeneralManager
from medchem_scout.general.ingest import expand_zip,local_text,source_blocks,discover,main_issue
from medchem_scout.general.workflow import GeneralWorkflow
from medchem_scout.general.ocr import OCRStore,run_ocr
from medchem_scout.general.si_text import name_windows,coverage
from medchem_scout.general.tables import prepare_tables,metric_header
from medchem_scout.clients.mineru_client import MinerUClient
from medchem_scout.core.evidence import contains_quote
from medchem_scout.config.settings import Settings


class GeneralTests(unittest.TestCase):
    def test_identifier_and_value_regressions(self):
        self.assertNotEqual(identity_key('1a'),identity_key('1A'))
        self.assertFalse(contains_label('1','Compound 10 IC50 50 nM'))
        self.assertFalse(contains_label('1a','Compound 1A'))
        self.assertTrue(contains_label('1A','Compound 1A'))
        self.assertFalse(contains_label('NIM5','Compound NIM5-1'))
        self.assertFalse(contains_label('1','Compound NIM5-1'))
        self.assertFalse(contains_label('1','Compound 10: IC50 0.1 nM'))
        self.assertFalse(contains_label('1','Compound 1.12a'))
        self.assertFalse(contains_label('NIM5','Compound NIM5α'))
        self.assertTrue(contains_label('1','Compound 1.'))
        self.assertTrue(value_issue('IC50','5 nM',['Compound 10 IC50 50 nM']))
        self.assertTrue(value_issue('IUPAC','ethanol',['Compound 7: propan-1-ol']))
        self.assertFalse(value_issue('IC50','50',['Compound 10 IC<sub>50</sub> 50 nM']))
        self.assertTrue(value_issue('IC50','50 nM',['Compound 10 IC50 50 uM']))
        self.assertFalse(value_issue('IC50','0.175 μM',['Compound D2: IC50 0.175μM']))
        self.assertFalse(value_issue('SAR','Active in MV-4-11; inactive in THP-1;',
            ['Active in MV-4-11. Inactive in THP-1.']))
        self.assertFalse(value_issue('IC50','3.16 nM',['IC50 was 3.16 nM.']))
        self.assertEqual(value_issue('IC50','3.1 nM',['IC50 was 3.16 nM.']),
            'numeric_value_not_supported_by_quote')
        self.assertEqual(value_issue('SAR','Compound 1.2 was active',['Compound 1.2.3 was active.']),
            'numeric_value_not_supported_by_quote')
        self.assertEqual(value_issue('Ki','50 nM',['Kinase inhibition IC50 = 50 nM']),'metric_not_supported_by_quote')
        self.assertEqual(value_issue('IC50','8',['pIC50 = 8']),'metric_not_supported_by_quote')
        self.assertFalse(value_issue('Dmax','90 %',['The maximum extent of protein degradation was 90 %.']))
        self.assertEqual(value_issue('Dmax','9 % protein remaining',['Ymax is the % protein remaining. The measure of maximal protein degradation (Ymax) is 9 %.']),'remaining_protein_is_not_dmax')
        self.assertEqual(value_issue('Dmax','9 %',['Ymax is the % protein remaining. The measure of maximal protein degradation (Ymax) is 9 %.']),'remaining_protein_is_not_dmax')
        self.assertFalse(value_issue('Dmax','51 %',['Ymin is the % protein remaining. Ymin = 49 %, or Dmax = 51 %.']))
        self.assertTrue(value_issue('IUPAC','(1R)-1-phenylethanol',['(1r)-1-phenylethanol']))
        self.assertFalse(value_issue('IUPAC','4-(2-hydroxypropan-2-yl)furan-2-sulfonamide',['4-(2-hydroxypropan-2-yl)- furan-2-sulfonamide']))
        self.assertFalse(value_issue('IUPAC','N-(5-(ethylsulfonamido)benzo[d]oxazol-2-yl)acetamide',['N-(5-(ethylsul-fonamido)benzo- [d]oxazol-2-yl)acetamide']))
        self.assertFalse(value_issue('IUPAC','2-(2,4-dimethoxyphenyl)-N-(5-(ethylsulfonamido)benzo[d]oxazol-2-yl)acetamide',['2-(2,4-dimethoxyphenyl)- N-(5-(ethylsul-fonamido)benzo[d]oxazol-2-yl)acetamide']))
        self.assertTrue(value_issue('IUPAC','2-(2,4-dimethoxyphenyl)acetamide',['2-(3,4-dimethoxyphenyl)acetamide']))

    def test_mineru_rich_text_does_not_leak_metadata(self):
        client=MinerUClient(Settings(),quiet=True)
        data=[[{'type':'paragraph','content':{'paragraph_content':[
            {'type':'text','content':'Compound D12 had '},
            {'type':'equation_inline','content':r'\mathrm { I C } _ { 5 0 }'},
            {'type':'text','content':' < 1 μM; alter '},
            {'type':'equation_inline','content':r'{ \mathrm { R } } _ { 3 }'},
            {'type':'text','content':' to improve potency.'}]}},
            {'type':'image','content':{'image_source':{'path':'images/a.jpg'},'image_caption':[]}}]]
        try:blocks=client.blocks_from_content_list(data)
        finally:client.session.close()
        self.assertEqual(len(blocks),1);text=blocks[0].text
        self.assertNotIn('equation_inline',text);self.assertNotIn('paragraph',text);self.assertNotIn('images/',text)
        self.assertIn('IC50',text);self.assertIn('R3',text)
        self.assertTrue(contains_quote('Compound D12 had IC₅₀ < 1 µM; alter R3 to improve potency.',text))
        self.assertFalse(contains_quote('Compound D12 had IC50 > 1 µM; alter R3 to improve potency.',text))

    def test_evidence_continuation_requires_adjacent_supported_text(self):
        common={'document_id':'d','file':'main.pdf','role':'main','locator':'test','block_type':'paragraph'}
        a={**common,'source_id':'a','page':1,'text':'Replacing phenyl decreased activity'}
        b={**common,'source_id':'b','page':2,'text':'compared to compound 2 at 1 μM.'}
        raw={'evidence':[{'source_id':'a','quote':'Replacing phenyl decreased activity compared to compound 2 at 1 μM.'}]}
        evidence=GeneralWorkflow.citations(raw,{'a':a,'b':b});self.assertEqual(evidence[0]['source_ids'],['a','b'])
        self.assertEqual(evidence[0]['page_end'],2)
        gap={**common,'source_id':'gap','text':'An unrelated intervening paragraph.'}
        self.assertEqual(GeneralWorkflow.citations(raw,{'a':a,'gap':gap,'b':b}),[])

    def test_publisher_csv_headers_are_validated(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'compounds.csv';p.write_text('Compound #,Compound Structure\n4,CCO\n')
            rows=read_compounds(p);self.assertEqual(rows[0]['compound_id'],'4');self.assertEqual(rows[0]['canonical_smiles'],'CCO')
            p.write_text('Compd.,SMILES\n1,CCO\n');self.assertEqual(read_compounds(p)[0]['compound_id'],'1')
            p.write_text('Compound #,Compound Structure\n4,no structure\n')
            with self.assertRaises(ValueError):read_compounds(p)

    def test_publisher_micro_unit_is_not_decoded_as_cjk(self):
        from medchem_scout.molglue.compound_csv import read_table
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'publisher.csv'
            p.write_bytes('Compound,SMILES,"PBMC IC50, µM"\n1,CCO,1.6\n'.encode('cp1252'))
            headers,rows=read_table(p)
            self.assertIn('PBMC IC50, µM',headers);self.assertEqual(rows[0][1]['PBMC IC50, µM'],'1.6')
            p.write_bytes('编号,SMILES,名称\n1,CCO,乙醇\n'.encode('gb18030'))
            self.assertEqual(read_table(p)[1][0][1]['名称'],'乙醇')

    def test_parse_only_resume_integrity_and_import(self):
        with tempfile.TemporaryDirectory() as td:
            import fitz
            root=Path(td);main=root/'main.pdf'
            doc=fitz.open();page=doc.new_page();page.insert_text((50,50),'Original article');doc.save(main);doc.close()
            store=OCRStore(root/'cache',Settings())
            with patch('medchem_scout.general.ocr.MinerUClient') as remote:
                with self.assertRaises(ValueError):store.parse(main,require_cached=True)
                parsed={'pages':1,'blocks':[{'text':'original result','page_index':1}]};store.save(main,parsed)
                self.assertEqual(store.parse(main,require_cached=True)[0]['text'],'original result')
                g={'article_id':'a','name':'1','main':str(main),'status':'ready','files':[]}
                state=run_ocr([g],root/'cache',root/'run',Settings(),workers=1)
                other=OCRStore(root/'second',Settings());self.assertEqual(other.import_manifest(root/'run/parse_manifest.json'),1)
                self.assertEqual(other.cached(main),parsed);remote.assert_not_called()
                atomic_json(store.location(main)/'parsed_document.json',{'pages':1,'blocks':[{'text':'modified result','page_index':1}]})
                with self.assertRaises(ValueError):store.parse(main,require_cached=True)
                with self.assertRaises(ValueError):other.import_manifest(root/'run/parse_manifest.json')

    def test_access_gate_is_rejected_without_ocr(self):
        import fitz
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);p=root/'main.pdf';doc=fitz.open();page=doc.new_page()
            page.insert_text((50,50),'JavaScript is disabled on your browser');doc.set_metadata({'title':'Security verification'});doc.save(p);doc.close()
            self.assertEqual(main_issue(p),'access_verification_page_not_article')
            self.assertEqual(discover(p,root/'cache')[0]['status'],'invalid_main')
            with patch('medchem_scout.general.ocr.MinerUClient') as remote:
                with self.assertRaises(ValueError):OCRStore(root/'cache',Settings()).parse(p)
                remote.assert_not_called()

    def test_si_identifier_fallback_and_coverage(self):
        blocks=[{'source_id':'s','document_id':'d','text':'Synthesis\nA rare systematic name (42).\n'}]
        self.assertEqual(name_windows(blocks),[])
        selected=name_windows(blocks,['42'],label_only=True)
        self.assertEqual(len(selected),1)
        self.assertEqual(coverage(blocks,selected+selected)['text_coverage'],1)

    def test_spreadsheet_preserves_sheet_row_and_skips_omics(self):
        import openpyxl
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);path=root/'SI.xlsx';book=openpyxl.Workbook();sheet=book.active;sheet.title='Omics'
            sheet.append(['Gene ID','Kinase family']);sheet.append(['GSPT1','test'])
            sheet=book.create_sheet('Compounds');sheet.append(['Supplementary table 2'])
            sheet.append(['Compound #','SMILES','IC50 (nM)']);sheet.append(['A','CCO',50]);book.save(path);book.close()
            group={'files':[{'path':str(path),'name':path.name,'role':'table','hash':file_hash(path)}]}
            converted,reports=prepare_tables(group,root/'cache',template()['fields'])
            self.assertEqual(len(converted['files']),1);file=converted['files'][0]
            self.assertEqual(file['sheet'],'Compounds');self.assertEqual(file['row_numbers'],[3])
            self.assertEqual(read_compounds(file['path'])[0]['canonical_smiles'],'CCO')
            self.assertFalse(metric_header('Ki','Kinase family'));self.assertTrue(metric_header('Kd','K_d (nM)'))

    def test_review_is_skipped_before_other_llm_tasks(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);main=root/'main.txt';main.write_text('A review of published NLRP3 inhibitors.')
            groups=discover(main,root/'cache');groups[0].update(main=str(main),status='ready')
            calls=[]
            class Fake:
                def ask_json(self,prompt):
                    calls.append(prompt);self_blocks=json.loads(prompt.split('\nDOCUMENT:\n')[1])
                    return {'classification':[{'document_type':'review','title':'A review','reason':'Summarizes prior publications.',
                        'evidence':[{'source_id':self_blocks[0]['source_id'],'quote':self_blocks[0]['text']}]}]}
            config={'groups':groups,'profile':template(),'cache':str(root/'cache')}
            result=GeneralWorkflow(root/'run',config,llm_factory=Fake).run()
            data=read_json(root/'run'/result['exports']['files']['knowledge.json'])
            self.assertEqual(len(calls),1);self.assertIn('TASK: ARTICLE_TYPE',calls[0])
            self.assertEqual(data['articles'][0]['status'],'skipped_review');self.assertEqual(data['compounds'],[])

    def test_absent_metric_does_not_trigger_paid_request(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);profile=template('degrader');workflow=GeneralWorkflow(root,{'profile':profile})
            blocks=[{'source_id':'s','text':'Compound 1 has EC50 = 50 nM.'}]
            with patch.object(workflow,'ask',side_effect=AssertionError('Unexpected API request')):
                values,rejected,coverage=workflow.properties([],blocks,Checkpoints(root/'checkpoints'),profile['fields'][0])
            self.assertEqual(values,[]);self.assertEqual(coverage['status'],'requested_metric_not_found_in_readable_source')

    def test_truncated_property_is_split_and_resumes_without_repeating_calls(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);calls=[]
            class Fake:
                def ask_json(self,prompt):
                    blocks=json.loads(prompt.split('\nDOCUMENT:\n')[1]);calls.append(len(blocks))
                    if len(blocks)>1:return {'parse_error':'json_not_found','raw_text':'truncated'}
                    return {'values':[{'value':blocks[0]['text']}]}
            workflow=GeneralWorkflow(root,{'profile':template()},llm_factory=Fake)
            store=Checkpoints(root/'checkpoints');blocks=[{'source_id':'a','text':'IC50 1 nM'},{'source_id':'b','text':'IC50 2 nM'}]
            result=workflow.ask_property(store,'field:IC50:0','Extract IC50',blocks)
            self.assertEqual(calls,[2,1,1]);self.assertEqual(len(result['values']),2)
            self.assertEqual(result['_execution']['mode'],'adaptive_split')
            second=GeneralWorkflow(root,{'profile':template()},llm_factory=Fake).ask_property(store,'field:IC50:0','Extract IC50',blocks)
            self.assertEqual(result,second);self.assertEqual(calls,[2,1,1])

    def test_explicit_multi_target_measurements_are_atomic_and_ambiguous_pairs_are_held(self):
        from medchem_scout.general.measurements import atomic_measurements
        row={'article_id':'a','observation_id':'old','target':'HDAC1; HDAC6','value':'HDAC1: 0.013±0.004; HDAC6: >5',
             'unit':'µM','scope':'compound','compound_ids':['c'],'evidence':[{'quote':'original'}],'review_flags':[]}
        values=atomic_measurements(row)
        self.assertEqual([(r['target'],r['value']) for r in values],[('HDAC1','0.013±0.004'),('HDAC6','>5')])
        self.assertEqual(len({r['observation_id'] for r in values}),2)
        self.assertTrue(all(r['compound_ids']==['c'] and r['evidence']==row['evidence'] for r in values))
        row['value']='0.013; >5'
        self.assertEqual(atomic_measurements(row)[0]['_measurement_issue'],'composite_measurement_requires_review')

    def test_review_cannot_rewrite_an_active_external_campaign(self):
        with tempfile.TemporaryDirectory() as td:
            manager=GeneralManager(td);root=Path(td)/'campaign';root.mkdir()
            atomic_json(root/'config.json',{'groups':[],'profile':template()})
            registered=manager.post('register',{'path':str(root)})
            with RunLock(root/'run.lock'):
                with self.assertRaises(ValueError):manager.post('review',{'id':registered['id'],'article_id':'a'*20})
            self.assertFalse((root/'review_overrides.json').exists())

    def test_synthesis_yield_inventory_requires_role_reconciliation(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);workflow=GeneralWorkflow(root,{'profile':template()})
            block={'source_id':'s','document_id':'d','file':'main.pdf','role':'main','page':1,'locator':'block:1',
                   'text':'<table><tr><td>Compound</td><td>Yield</td></tr><tr><td>38</td><td>53%</td></tr></table> Compound 38 was an intermediate. Compound 7 was inactive in the assay.'}
            ev=lambda q:[{'source_id':'s','quote':q}]
            def ask(store,key,instruction,data,expected):
                if key.startswith('inventory:'):return {'compounds':[
                    {'label':'38','role':'tested','evidence':ev('<tr><td>38</td><td>53%</td></tr>')},
                    {'label':'7','role':'tested','evidence':ev('Compound 7 was inactive in the assay.')}]}
                return {'decisions':[{'label':'38','decision':'exclude','role':'intermediate','reason':'Only a synthetic intermediate.',
                                     'evidence':ev('Compound 38 was an intermediate.')} ]}
            with patch.object(workflow,'ask',side_effect=ask):compounds,excluded,_=workflow.inventory([block],Checkpoints(root/'checkpoints'))
            self.assertEqual([c['label'] for c in compounds],['7'])
            self.assertEqual(excluded[0]['reason'],'excluded_after_role_review')

    def test_quota_replaces_reviews_without_extracting_extra_articles(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);groups=[];seen=[]
            for i,text in enumerate(['REVIEW of prior studies','ORIGINAL study A','ORIGINAL study B','EXTRA study'],1):
                path=root/f'main{i}.txt';path.write_text(text);g=discover(path,root/'cache')[0]
                g.update(name=str(i),main=str(path),status='ready');groups.append(g)
            class Fake:
                def ask_json(self,prompt):
                    blocks=json.loads(prompt.split('\nDOCUMENT:\n')[1]);first=blocks[0]
                    if 'TASK: ARTICLE_TYPE' in prompt:
                        seen.append(first['text'])
                        return {'classification':[{'document_type':'review' if 'REVIEW' in first['text'] else 'research',
                            'evidence':[{'source_id':first['source_id'],'quote':first['text']}]}]}
                    if 'TASK: COMPOUND_INVENTORY' in prompt:return {'compounds':[]}
                    return {'values':[]}
            config={'groups':groups,'profile':template(),'cache':str(root/'cache'),'workers':2}
            state=GeneralWorkflow(root/'run',config,llm_factory=Fake).run_quota(2)
            self.assertEqual(state['completed_research'],2);self.assertEqual(state['status'],'completed')
            self.assertNotIn('EXTRA study',seen)
            data=read_json(root/'run'/state['exports']['files']['knowledge.json'])
            self.assertEqual(sum(a['status']=='skipped_review' for a in data['articles']),1)

    def test_all_inputs_have_results_and_reviews_are_not_extracted(self):
        from medchem_scout.general.audit import audit_run
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);groups=[];seen=[]
            for i,text in enumerate(['REVIEW of prior studies','ORIGINAL study A','ORIGINAL study B'],1):
                path=root/f'main{i}.txt';path.write_text(text);g=discover(path,root/'cache')[0]
                g.update(name=str(i),main=str(path),status='ready');groups.append(g)
            class Fake:
                def ask_json(self,prompt):
                    blocks=json.loads(prompt.split('\nDOCUMENT:\n')[1]);first=blocks[0]
                    if 'TASK: ARTICLE_TYPE' in prompt:
                        seen.append(first['text'])
                        return {'classification':[{'document_type':'review' if 'REVIEW' in first['text'] else 'research',
                            'evidence':[{'source_id':first['source_id'],'quote':first['text']}]}]}
                    if 'TASK: COMPOUND_INVENTORY' in prompt:return {'compounds':[]}
                    return {'values':[]}
            config={'groups':groups,'profile':template(),'cache':str(root/'cache'),'workers':2,'all_papers':True}
            state=GeneralWorkflow(root/'run',config,llm_factory=Fake).run()
            self.assertEqual(state['status'],'completed');self.assertEqual(len(seen),3)
            report=audit_run(root/'run');self.assertEqual(report['status'],'passed')
            self.assertEqual(report['research_articles'],2);self.assertEqual(report['skipped_reviews'],1)

    def test_legacy_rejects_fabricated_name_and_number(self):
        with tempfile.TemporaryDirectory() as td:
            p=load_profile();p['fields']={'IC50':{'instruction':'IC50','enabled':True}}
            w=Workflow(td,{'profile':p});b={'source_id':'s','text':'Compound 10 IC50 50 nM','file':'main','page_index':1}
            response={'records':[{'label':'1','fields':{'IC50':'5 nM'},'evidence':[{'field':'IC50','source_id':'s','quote':b['text']}]}]}
            with patch.object(w,'ask',return_value=response):r=w.extract_chunk(Checkpoints(Path(td)/'cp'),[b],'fields',0)
            self.assertFalse(r[0]['fields']);self.assertIn('unverified_compound_label',r[0]['review_flags'])

    def test_irrelevant_csv_is_not_mapping_failure(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'matrix.csv';p.write_text('gene,expression\nTP53,5\n')
            self.assertEqual(read_compounds(p),[])

    def test_si_cannot_call_ocr(self):
        with tempfile.TemporaryDirectory() as td:
            with patch('medchem_scout.general.ocr.MinerUClient') as remote:
                with self.assertRaises(ValueError):OCRStore(td,Settings()).parse('si.pdf',role='si')
                remote.assert_not_called()
            p=Path(td)/'si.txt';p.write_text('Compound 7: ethanol')
            self.assertIn('ethanol',local_text(p)[0]['text'])
            p.write_text('Compound 7: ethanol',encoding='utf-16')
            self.assertEqual(local_text(p)[0]['text'],'Compound 7: ethanol')

    def test_archives_reject_traversal_and_preserve_nested_files(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);p=root/'bad.zip'
            with zipfile.ZipFile(p,'w') as z:z.writestr('../escape.txt','bad')
            with self.assertRaises(ValueError):expand_zip(p,root/'cache')
            with zipfile.ZipFile(root/'good.zip','w') as z:z.writestr('paper/SI.txt','Compound 1 ethanol')
            files=expand_zip(root/'good.zip',root/'cache')
            self.assertEqual(files[0].read_text(),'Compound 1 ethanol');self.assertFalse((root/'escape.txt').exists())

    def test_field_scope_and_source_contract(self):
        p=template();self.assertEqual(p['fields'][-1]['scope'],'auto')
        p['fields'][0]['sources']=['si']
        with self.assertRaises(ValueError):validate(p)
        p=template();p['fields'].append(dict(p['fields'][0]))
        with self.assertRaises(ValueError):validate(p)
        p=template();p['fields'][0]['name']='compound_id'
        with self.assertRaises(ValueError):validate(p)
        p=template();p['fields'][0]['name']='SMILES'
        with self.assertRaises(ValueError):validate(p)
        p=template();p['fields'][0]['name']='Plasma t1/2 (h)'
        self.assertEqual(validate(p)['fields'][0]['name'],'Plasma t1/2 (h)')

    def test_full_pipeline_article_sar_stored_once_and_resume(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);main=root/'main.txt';main.write_text('Compound 1 ethanol. Compound 2 propan-1-ol. IC50 of compound 1 was 50 nM. Larger groups reduced potency.')
            groups=discover(main,root/'cache');groups[0]['files'][0]['role']='main';groups[0].update(main=str(main),status='ready')
            p=template();p['fields']=[f for f in p['fields'] if f['name'] in {'IC50','SAR'}]
            calls=[]
            class Fake:
                def ask_json(self,prompt):
                    calls.append(prompt);blocks=json.loads(prompt.split('\nDOCUMENT:\n')[1]);sid=blocks[0]['source_id']
                    ev=lambda text:[{'source_id':sid,'quote':text}]
                    if 'TASK: ARTICLE_TYPE' in prompt:return {'classification':[{'document_type':'research','reason':'Original compound results.','evidence':ev('Compound 1 ethanol.')} ]}
                    if 'TASK: COMPOUND_INVENTORY' in prompt:return {'compounds':[{'label':'1','role':'final','evidence':ev('Compound 1 ethanol.')},{'label':'2','role':'tested','evidence':ev('Compound 2 propan-1-ol.')}],'title':'Study','doi':'10.1234/test','document_type':'research'}
                    if 'TASK: IUPAC_ONLY' in prompt:return {'names':[{'label':'1','iupac':'ethanol','evidence':ev('Compound 1 ethanol.')} ]}
                    if '"name": "IC50"' in prompt:return {'values':[{'scope':'compound','labels':['1'],'value':'50','unit':'nM','statement':'IC50 of compound 1 was 50 nM.','evidence':ev('IC50 of compound 1 was 50 nM.')} ]}
                    return {'values':[{'scope':'article','labels':[],'value':'Larger groups reduced potency.','statement':'Larger groups reduced potency.','design_summary':'Larger groups reduce potency','evidence':ev('Larger groups reduced potency.')} ]}
            config={'groups':groups,'profile':p,'cache':str(root/'cache'),'workers':1}
            with patch.object(GeneralWorkflow,'resolve_names',return_value={'ethanol':'CCO'}):
                first=GeneralWorkflow(root/'run',config,llm_factory=Fake).run();before=len(calls)
                second=GeneralWorkflow(root/'run',config,llm_factory=Fake).run()
            self.assertEqual(len(calls),before);self.assertEqual(first['status'],'completed')
            data=read_json(root/'run'/second['exports']['files']['knowledge.json'])
            self.assertEqual(len(data['articles']),1);self.assertEqual(len(data['sar_statements']),1)
            self.assertEqual(data['sar_statements'][0]['scope'],'article')
            self.assertTrue(all(not c['sar_statement_ids'] for c in data['compounds']))
            self.assertTrue(all('SAR' not in c for c in data['compounds']))
            db=sqlite3.connect(root/'run'/second['exports']['files']['knowledge.sqlite'])
            self.assertEqual(db.execute('PRAGMA integrity_check').fetchone()[0],'ok');self.assertEqual(db.execute('PRAGMA foreign_key_check').fetchall(),[])
            self.assertEqual(db.execute('SELECT COUNT(*) FROM review_queue').fetchone()[0],len(data['review_queue']));db.close()
            with zipfile.ZipFile(root/'run'/second['exports']['files']['knowledge.xlsx']) as z:self.assertIsNone(z.testzip())
            self.assertEqual(sum('"name": "SAR"' in c for c in calls),1)
            # Changing one property does not re-extract names, inventory or SAR.
            p['fields'][0]['instruction']+=' Preserve all assays.'
            with patch.object(GeneralWorkflow,'resolve_names',return_value={'ethanol':'CCO'}):GeneralWorkflow(root/'run',config,llm_factory=Fake).run()
            self.assertEqual(len(calls),before+1)


if __name__=='__main__':unittest.main()
