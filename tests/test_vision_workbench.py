import csv
import io
import json
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.request import urlopen, Request

from medchem_scout.core.checkpoints import atomic_json, atomic_bytes, read_json, digest
from medchem_scout.vision.supplement import supplement, preview
from medchem_scout.vision.pipeline import export_article
from medchem_scout.vision.workbench import run, options
from medchem_scout.vision.api import save_override
from medchem_scout.molglue.jobs import prepare_config
from medchem_scout.web.server import make_server
from tests import test_vision as fixtures
from tests.test_vision import FakeVLM


def csv_file(path, rows):
    buffer=io.StringIO(newline='')
    writer=csv.DictWriter(buffer, fieldnames=list(rows[0]))
    writer.writeheader();writer.writerows(rows)
    atomic_bytes(path,buffer.getvalue().encode('utf-8-sig'))


class WorkbenchTests(unittest.TestCase):
    def fixture(self, root):
        archive, _ = fixtures.VisionTests().make_inventory(root)
        cached=root/'cache/parser/hash';cached.mkdir(parents=True)
        archive.rename(cached/'mineru_full.zip')
        pdf=root/'paper.pdf';pdf.write_bytes(b'original PDF fixture')
        gid=digest([str(pdf.resolve()),[]])[:16]
        config=root/'source/config.json'
        atomic_json(config,{'groups':[{'id':gid,'name':'文章A','main':str(pdf),'si':[]}], 'cache_directory':str(root/'cache'),'backend':'mineru'})
        return config,gid

    def test_article_scoped_csv_merge_idempotent_preserves_columns(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source=root/'source.csv'
            rows=[{'ArticleID':'A','Name':'7','Original':'unchanged'}, {'ArticleID':'B','Name':'7','Original':'second'}, {'ArticleID':'?','Name':'7','Original':'unknown'}]
            csv_file(source,rows)
            manifest={'articles':[{'id':'a','name':'A','folder':'A'},{'id':'b','name':'B','folder':'B'}]}
            for aid,folder in [('a','A'),('b','B')]:
                atomic_json(root/folder/'export_rows.json',[{'DocumentID':aid,'CompoundID':aid+'7','CompoundName':'7',
                    'WB_1':folder+'/WB/1.png','WB_id_1':'7','WB_Activity_1':'reduced '+folder,'ImageExtractionStatus':'完成'}])
            original=source.read_bytes()
            first=supplement(source,root,manifest)
            self.assertEqual(first[0]['WB_1'],'A/WB/1.png')
            self.assertEqual(first[1]['WB_Activity_1'],'reduced B')
            self.assertEqual(first[2]['Original'],'unknown')
            self.assertEqual(first[0]['DocumentID'],'a')
            self.assertEqual(source.read_bytes(),original)
            second=supplement(root/'supplemented.csv',root,manifest)
            self.assertEqual(first,second)
            self.assertEqual(preview(source,manifest)['article_unmatched'],1)

    def test_four_modes_validate_and_visual_job(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,gid=self.fixture(root)
            for mode in ('text','images','text_images','supplement'):
                self.assertEqual(options({'execution_mode':mode})['execution_mode'],mode)
            config=prepare_config({'execution_mode':'images','vision_source':str(source)},root/'job')
            atomic_json(root/'job/state.json',{'status':'queued','tasks':{}})
            state=run(root/'job',config,threading.Event(),FakeVLM())
            self.assertEqual(state['status'],'completed')
            self.assertTrue((root/'job/vision/results.csv').exists())
            self.assertIn('image_results.zip',state['exports']['files'])
            rows=read_json(root/'job/vision/文章A/export_rows.json')
            self.assertEqual(rows[0]['DocumentID'],gid)
            self.assertNotIn('not completed',rows[0]['ReviewNotes'])
            self.assertIn('completed: 1',rows[0]['ImageExtractionStatus'])

    def test_csv_supplement_job_and_manual_override_survives_export(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,gid=self.fixture(root)
            csvpath=root/'input.csv';csv_file(csvpath,[{'ArticleID':'文章A','Name':'7','TextActivity':'text preserved'}])
            job=root/('a'*32)
            config=prepare_config({'execution_mode':'supplement','vision_source':str(source),'vision_csv':str(csvpath)},job)
            atomic_json(job/'state.json',{'status':'queued','tasks':{}})
            run(job,config,threading.Event(),FakeVLM())
            from medchem_scout.molglue.jobs import JobManager
            manager=JobManager(root)
            observations=read_json(job/'vision/文章A/observations.json')
            obs=observations[0]
            matches=[{**obs['compounds'][0],'observation':'人工核对后的活性描述'}]
            save_override(manager,{'run_id':'a'*32,'article_id':gid,'observation_id':obs['observation_id'],
                                  'baseline':obs['baseline'],'compounds':matches,'bbox':[0,0,1,1]})
            article=read_json(job/'vision/manifest.json')['articles'][0]
            rows=export_article(job/'vision/文章A',article,read_json(job/'vision/文章A/figures.json'))
            self.assertIn('人工核对',rows[0]['WB_Activity_1'])
            with (job/'vision/supplemented.csv').open(encoding='utf-8-sig',newline='') as stream:
                result=list(csv.DictReader(stream))[0]
            self.assertEqual(result['TextActivity'],'text preserved')
            self.assertIn('人工核对',result['WB_Activity_1'])

    def test_visual_http_routes_and_traversal(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);server=make_server(root,0)
            thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
            base='http://127.0.0.1:'+str(server.server_port)
            try:
                with urlopen(base+'/vision.js') as r:
                    js=r.read().decode()
                self.assertIn('text_images',js)
                self.assertIn('supplement',js)
                with urlopen(base+'/api/config') as r:
                    token=json.load(r)['token']
                request=Request(base+'/api/vision/override',data=b'{}',headers={'Content-Type':'application/json'},method='POST')
                from urllib.error import HTTPError
                with self.assertRaises(HTTPError) as caught:urlopen(request)
                self.assertEqual(caught.exception.code,403)
            finally:
                server.shutdown();server.server_close();thread.join()

    def test_combined_publish_and_visual_only_resume_preserve_text(self):
        from medchem_scout.molglue.review import export_generation
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,gid=self.fixture(root)
            original=read_json(source)
            job=root/'job'
            config=prepare_config({'execution_mode':'text_images','groups':original['groups'],
                                   'cache_directory':original['cache_directory'],'backend':'mineru'},job)
            record={'record_id':'r7','document_id':gid,'label':'7','fields':{'Name':'7','PrimaryTargetDegInfo':'original text'},'review_flags':[],'evidence':[]}
            atomic_json(job/'tasks'/gid/'records.json',[record])
            exported=export_generation(job,[record],{})
            atomic_json(job/'text_export_manifest.json',exported)
            atomic_json(job/'state.json',{'tasks':{},'status':'queued'})
            state=run(job,config,threading.Event(),FakeVLM())
            self.assertIn('molgluedb_import.csv',state['exports']['files'])
            self.assertIn('supplemented.csv',state['exports']['files'])
            config.update(vision_only_resume=True,vision_articles=[gid])
            atomic_json(job/'state.json',{'tasks':{},'status':'queued'})
            run(job,config,threading.Event(),FakeVLM())
            with (job/'vision/supplemented.csv').open(encoding='utf-8-sig',newline='') as stream:
                result=list(csv.DictReader(stream))[0]
            self.assertEqual(result['PrimaryTargetDegInfo'],'original text')
            self.assertEqual(result['DocumentID'],gid)
            self.assertTrue(result['WB_1'])

    def test_pause_does_not_mark_unselected_as_failure(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,gid=self.fixture(root)
            job=root/'job';config=prepare_config({'execution_mode':'images','vision_source':str(source)},job)
            stop=threading.Event();stop.set()
            state=run(job,config,stop,FakeVLM())
            self.assertEqual(state['status'],'paused')

    def test_single_article_rerun_keeps_other_article_exports(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,gid=self.fixture(root)
            original=read_json(source)
            second=root/'second.pdf';second.write_bytes(b'original PDF fixture')
            second_id=digest([str(second.resolve()),[]])[:16]
            original['groups'].append({'id':second_id,'name':'文章B','main':str(second),'si':[]})
            atomic_json(source,original)
            job=root/'job';config=prepare_config({'execution_mode':'images','vision_source':str(source)},job)
            run(job,config,threading.Event(),FakeVLM())
            config['vision_articles']=[gid]
            run(job,config,threading.Event(),FakeVLM())
            self.assertEqual(len(read_json(job/'vision/manifest.json')['articles']),2)
            with (job/'vision/results.csv').open(encoding='utf-8-sig',newline='') as stream:
                rows=list(csv.DictReader(stream))
            self.assertEqual({r['ArticleID'] for r in rows},{'文章A','文章B'})


if __name__=='__main__':unittest.main()
