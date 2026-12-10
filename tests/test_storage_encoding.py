import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from medchem_scout.core.checkpoints import atomic_bytes, Checkpoints
from medchem_scout.molglue.compound_csv import read_table
from medchem_scout.molglue.storage import upload_bytes, directory
from medchem_scout.molglue.engine import Workflow, local_blocks
from medchem_scout.molglue.profile import load_profile


class StorageEncodingTests(unittest.TestCase):
    def test_encoding_is_explicit_and_lossless(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'structures.csv'
            text='Name,SMILES\nThomä,CCO\n'
            atomic_bytes(p,text.encode('cp1252'))
            with self.assertRaisesRegex(ValueError,'structures.csv.*CSV encoding could not be identified'):
                read_table(p)
            self.assertEqual(read_table(p,'cp1252')[1][0][1]['Name'],'Thomä')
            for encoding in ('utf-16','utf-8-sig'):
                atomic_bytes(p,'Name,SMILES\n中文,CCO\n'.encode(encoding))
                self.assertEqual(read_table(p)[1][0][1]['Name'],'中文')
                self.assertEqual(read_table(p,'cp1252')[1][0][1]['Name'],'中文')

    def test_upload_content_is_shared_not_overwritten(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); a=root/'uploads/a/main.pdf'; b=root/'uploads/b/main.pdf'
            upload_bytes(root,a,b'pdf fixture'); upload_bytes(root,b,b'pdf fixture')
            self.assertTrue(os.path.samefile(a,b))
            self.assertEqual(len(list((root/'objects').iterdir())),1)
            with self.assertRaises(ValueError): upload_bytes(root,a,b'changed')
            self.assertEqual(a.read_bytes(),b'pdf fixture')
            with self.assertRaises(ValueError): directory('relative',root)

    def test_shared_parse_rebinds_provenance_and_reuses_across_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); a=root/'a.txt'; b=root/'b.txt'
            atomic_bytes(a,b'Same full text'); atomic_bytes(b,b'Same full text')
            c={'profile':load_profile(),'backend':'local_text','cache_directory':str(root/'cache')}
            with patch('medchem_scout.molglue.engine.local_blocks', wraps=local_blocks) as reader:
                w=Workflow(root/'run1',c)
                first=w.parse(a,root/'run1/tasks/p',Checkpoints(root/'run1/checkpoints'),'p')
                w2=Workflow(root/'run2',c)
                second=w2.parse(b,root/'run2/tasks/p',Checkpoints(root/'run2/checkpoints'),'p')
                self.assertEqual(reader.call_count,1)
                self.assertNotEqual(first[0]['source_id'],second[0]['source_id'])
                self.assertEqual(second[0]['file'],'b.txt')
                atomic_bytes(b,b'New content')
                w2.parse(b,root/'run2/tasks/p',Checkpoints(root/'run2/checkpoints'),'p')
                self.assertEqual(reader.call_count,2)
            self.assertFalse((root/'run2/tasks/p/parser').exists())
