import csv
import gzip
from pathlib import Path
import shutil
import tempfile
import unittest
import zipfile
import xml.etree.ElementTree as ET
from anno import engine,figures,go_tools,projects,search_io,go_score


class NextVersion(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(prefix='검증 070 ')
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.config=engine.Config(*[str(engine.ROOT/'examples'/name) for name in
            ('proteins.faa','genes.gff3','reference.faa','functions.tsv')],policy='')
        self.out=self.root/'align.tsv'

    def external(self,text):
        self.config.source='external'
        self.config.db=''
        self.config.external=str(self.out)
        self.out.write_text(text,encoding='utf8')
        return engine.analyze(self.config,self.root)

    def test_external(self):
        h='PROT_A\tDEMO_01\t90\t109\t1\t0\t1\t109\t1\t109\t1e-27\t109'
        rows,info=self.external(h.replace('DEMO_01','DEMO_02').replace('1e-27','1e-18')+'\n'+h)
        self.assertEqual(rows[0].product,'Demo protein A')
        self.assertEqual(rows[0].method,'external-TSV')
        self.assertFalse(rows[2].hit)
        self.assertEqual(info['hit_import']['alignments'],2)
        for data in (h.replace('PROT_A','ZZZ'),h+'\t100\t110',h.replace('90','NaN'),'',h+'\t111'):
            with self.assertRaises(ValueError):
                self.external(data)

    def test_xml(self):
        header='<BlastOutput><BlastOutput_program>blastp</BlastOutput_program><Iteration>'
        xml=header+'''<Iteration_query-def>PROT_A</Iteration_query-def><Iteration_query-len>110</Iteration_query-len>
          <Iteration_hits><Hit><Hit_id>gnl|BL_ORD_ID|1</Hit_id><Hit_def>DEMO_01 Protein</Hit_def>
          <Hit_len>110</Hit_len><Hit_hsps><Hsp><Hsp_bit-score>45</Hsp_bit-score><Hsp_evalue>1e-9</Hsp_evalue>
          <Hsp_query-from>1</Hsp_query-from><Hsp_query-to>2</Hsp_query-to><Hsp_hit-from>1</Hsp_hit-from>
          <Hsp_hit-to>2</Hsp_hit-to><Hsp_identity>2</Hsp_identity><Hsp_align-len>2</Hsp_align-len>
          <Hsp_qseq>DY</Hsp_qseq></Hsp></Hit_hsps></Hit></Iteration_hits></Iteration></BlastOutput>'''
        self.assertEqual(self.external(xml)[0][0].hit,'DEMO_01')
        for data in (xml.replace('DY','TT'),xml.replace('blastp','blastx'),xml.replace('110','109')):
            with self.assertRaises(ValueError):self.external(data)

    def test_blast(self):
        try:
            search_io.executable('blastp')
            search_io.executable('makeblastdb')
        except FileNotFoundError:
            self.skipTest('BLAST+ optional')
        self.config.source='blastp'
        self.config.word_size='6'
        self.config.threshold='18.8'
        for _ in range(2):
            rows,rep=engine.analyze(self.config,self.root)
            self.assertEqual([r.hit for r in rows],['DEMO_01','DEMO_02','','DEMO_01'])
            self.assertIn('NCBI-BLAST+',rows[0].method)
            self.assertNotIn('-window_size',rep['options'])

    def test_project(self):
        rows,rep=engine.analyze(self.config,self.root)
        rows[0].accepted=True
        rows[0].product='기능 수정'
        rows[0].edited=True
        rows[0].policy='a'
        rows[0].scores=[go_score.Evidence('GO:0000001','A','IDA',60,0,1,1,'',60,60)]
        dest=self.root/'프로젝트.annostudio'
        projects.save(dest,rows,rep,{},view=dict(selected='PROT_A'))
        new,r,res,old,v,t=projects.load(dest)
        self.addCleanup(t.cleanup)
        self.assertEqual(new,rows)
        self.assertEqual(v['selected'],'PROT_A')
        self.assertNotEqual(rep['config']['gff'],r['config']['gff'])
        self.assertEqual(engine.export(self.root,new,r)[1],1)
        original=dest.read_bytes()
        with self.assertRaises(InterruptedError):
            projects.save(dest,rows,rep,{},cancel=lambda:True)
        self.assertEqual(original,dest.read_bytes())

    def test_faa(self):
        p=self.root/'input.faa.gz'
        with gzip.open(p,'wt') as f:f.write('>seq1 title\nMA*\n>seq2\nKT\n')
        folder,num=search_io.export_fasta(p,self.root,1)
        self.assertEqual(num,2)
        self.assertEqual((folder/'proteins_0001.faa').read_text(),'>seq1\nMA\n')
        for data in ('>q\nA*G','>q\nA\n>q\nB','>q\nMA?'):
            with gzip.open(p,'wt') as f:f.write(data)
            with self.assertRaises(ValueError):search_io.export_fasta(p,self.root)

    def test_table(self):
        rows,rep=engine.analyze(self.config,self.root)
        rows[0].product='=SUM(123)'
        f=figures.data(rows,{},'annotations')
        for ext in ('xlsx','tsv','csv'):
            out=self.root/('table.'+ext)
            figures.table(out,f)
            if ext=='xlsx':
                with zipfile.ZipFile(out) as z:
                    self.assertIsNone(z.testzip())
                    sheet=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
                    self.assertFalse(sheet.findall('.//{*}f'))
                    self.assertEqual(len(sheet.findall('.//{*}row')),5)
            else:
                self.assertIn("'=SUM",out.read_text(encoding='utf-8-sig'))
        f=figures.data(rows,{},'identity')
        self.assertEqual(sum(r[1] for r in f.rows),3)
        self.assertEqual(f.rows[-1][1],3)
        self.assertEqual(figures.data(rows,{}).rows[0][1],4)

    def test_filters(self):
        rows,_=go_tools.load_base(self.config.fasta)
        tab=go_tools.Result({'study':2,'background':4,'unit':'protein','alpha':0.05},(),
            [('GO:0000001','MF','a',1,2,1,4,2,.1,.3,0,''),('GO:0000002','BP','b',2,2,2,4,2,.01,.03,1,'')])
        f=figures.data(rows,{'enrichment':tab},'enrichment')
        self.assertEqual(len(f.points),1)
        self.assertEqual(f.rows[0][1],'BP')
        self.assertFalse(figures.data(rows,{'enrichment':tab},'enrichment',aspect='MF').points)
