import ctypes
import os
from pathlib import Path
import tempfile
import unittest
from contextlib import nullcontext
from dataclasses import replace
from unittest.mock import patch
from anno import engine, search_io


class WindowsSearch(unittest.TestCase):
    @unittest.skipUnless(os.name=='nt','Windows paths')
    def test_failed_index_cleanup(self):
        created=[]
        def fail(tool,*args):
            if tool=='blastp':
                return 'test'
            prefix=Path(args[args.index('-out')+1])
            created.append(prefix.parent)
            prefix.with_suffix('.pin').write_bytes(b'incomplete')
            raise RuntimeError('index interrupted')
        with tempfile.TemporaryDirectory(prefix='cache failure ') as tmp:
            root=Path(tmp)
            cfg=engine.Config('',db=str(engine.ROOT/'examples'/'reference.faa'),source='blastp')
            with patch.object(search_io,'windows_path',lambda p:p), \
                 patch.object(search_io,'executable',lambda name,folder:name), \
                 patch.object(engine,'command',lambda args,work,cancel,exe:fail(exe,*args)):
                with self.assertRaisesRegex(RuntimeError,'index interrupted'):
                    with engine.search_directory(root) as work:
                        search_io.local(cfg,Path(work),root,{'db':'test'},lambda *a:None,lambda:False,{})
            self.assertEqual(len(created),1)
            self.assertFalse(created[0].exists())
            self.assertEqual(list(root.iterdir()),[])
            with patch.object(search_io,'windows_path',lambda p:p), \
                 patch.object(search_io,'staging_bases',return_value=[root]):
                with self.assertRaisesRegex(OSError,'TEMP.*공백'):
                    search_io.build_index(fail,root)

    @unittest.skipUnless(os.name=='nt','Windows paths')
    def test_blast_cache_paths(self):
        for tool in ('blastp','makeblastdb'):
            try:
                search_io.executable(tool)
            except FileNotFoundError:
                self.skipTest('BLAST+ optional')
        def unchanged(src,dest,size):
            dest.value=src
            return len(src)
        examples=engine.ROOT/'examples'
        cfg=engine.Config(str(examples/'proteins.faa'),db=str(examples/'reference.faa'),
                          source='blastp',policy='',word_size='6',threshold='18.8')
        for prefix in ('space cache ','한글 캐시 '):
            for mode in ('native','unchanged','failed'):
                with self.subTest(prefix=prefix,mode=mode),tempfile.TemporaryDirectory(prefix=prefix) as tmp:
                    root=Path(tmp)
                    mock=nullcontext() if mode=='native' else patch.object(
                        ctypes.windll.kernel32,'GetShortPathNameW',
                        unchanged if mode=='unchanged' else lambda *args:0)
                    with mock,patch.object(search_io,'build_index',wraps=search_io.build_index) as build:
                        for i in range(3):
                            current=cfg if i<2 else replace(cfg,db=str(next(root.glob('ncbi_*/*.pin'))))
                            rows,_=engine.analyze(current,root)
                            self.assertEqual([r.hit for r in rows],['DEMO_01','DEMO_02','','DEMO_01'])
                        self.assertEqual(build.call_count,1)

    def test_delayed_release(self):
        error=PermissionError('sharing violation')
        error.winerror=32
        with patch.object(engine.tempfile,'TemporaryDirectory') as temp,patch.object(engine.time,'sleep'):
            cleanup=temp.return_value.cleanup
            cleanup.side_effect=[error,error,None]
            with engine.search_directory('cache') as path:
                self.assertEqual(path,temp.return_value.name)
            self.assertEqual(cleanup.call_count,3)

    def test_real_error_visible(self):
        with patch.object(engine.tempfile,'TemporaryDirectory') as temp:
            cleanup=temp.return_value.cleanup
            cleanup.side_effect=PermissionError('access')
            with self.assertRaises(PermissionError):
                with engine.search_directory('cache'):
                    pass
            self.assertEqual(cleanup.call_count,1)
