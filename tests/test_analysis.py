import gzip
import tempfile
import unittest
from pathlib import Path
import pyhmmer as ph
from anno import engine, gff

class TestAnalysis(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory(prefix='검증 ')
        self.addCleanup(tmp.cleanup)
        self.tmp=Path(tmp.name)
        self.cfg=engine.Config(*[str(engine.ROOT/'examples'/name) for name in
            ('proteins.faa','genes.gff3','reference.faa','functions.tsv')],policy='')
        self.g=self.tmp/'테스트.gff3'
        self.g.write_bytes(Path(self.cfg.gff).read_bytes())
        self.cfg.gff=str(self.g)

    def test_native_search(self):
        orig=self.g.read_bytes()
        rows,rep=engine.analyze(self.cfg,self.tmp)
        self.assertEqual([r.hit for r in rows],['DEMO_01','DEMO_02','','DEMO_01'])
        self.assertEqual([r.mapping.target for r in rows],['tA','tB','tC',''])
        self.assertEqual(rows[0].go,['GO:0003674'])
        for r in rows:
            r.accepted=r.available
        dest,n=engine.export(self.tmp,rows,rep)
        self.assertEqual(n,2)
        self.assertEqual(orig,self.g.read_bytes())
        new=(dest/'annotated.gff3').read_bytes()
        for a,b in zip(orig.splitlines(),new.splitlines(),strict=True):
            self.assertEqual(a.split(b'\t')[:8],b.split(b'\t')[:8])
        self.assertIn(b'product=Original;',new)
        self.assertIn(b'annostudio_product=Demo protein B',new)
        self.assertTrue(engine.analyze(self.cfg,self.tmp)[1]['reused_hits'])
        self.g.write_bytes(orig+b'# changed\n')
        with self.assertRaises(ValueError):
            engine.export(self.tmp,rows,rep)

    def test_no_write_unchecked(self):
        with gzip.open(str(self.g)+'.gz','wb') as f:
            f.write(self.g.read_bytes()+b'##FASTA\n>demo\nACTG\n')
        self.cfg.gff+='.gz'
        rows,rep=engine.analyze(self.cfg,self.tmp)
        dest,n=engine.export(self.tmp,rows,rep)
        self.assertEqual(n,0)
        self.assertEqual((dest/'annotated.gff3').read_bytes(),self.g.read_bytes()+b'##FASTA\n>demo\nACTG\n')

    def test_ambiguous_alias(self):
        self.g.write_text(self.g.read_text().replace('PROT_B','PROT_A'))
        self.assertEqual(gff.map_ids(self.g,['PROT_A'])['PROT_A'].state,'ambiguous')

    def test_many_to_one(self):
        res=gff.map_ids(self.g,['PROT_A','tA'])
        self.assertEqual([m.state for m in res.values()],['ambiguous','ambiguous'])

    def test_duplicate_query(self):
        p=self.tmp/'bad.fa'
        p.write_text('>a\nKLM\n>a\nAAA\n')
        self.cfg.fasta=str(p)
        with self.assertRaises(ValueError):
            engine.analyze(self.cfg,self.tmp)

    def test_escape_and_dedup(self):
        rec=engine.Record('q',gff.Mapping(),product='A;B,C%=D',go=['GO:0003674','GO:0008150'])
        new=gff.update_field('ID=tx;Ontology_term=GO:0008150',rec)
        self.assertIn('A%3BB%2CC%25%3DD',new)
        self.assertEqual(gff.update_field(new,rec),new)

    def test_cancel(self):
        with self.assertRaises(InterruptedError):
            engine.analyze(self.cfg,self.tmp,cancel=lambda:True)

    def test_profile(self):
        alphabet=ph.easel.Alphabet.amino()
        seq=next(engine.read_fasta(self.cfg.fasta))[1]
        msa=ph.easel.TextMSA(name='DEMO',sequences=[ph.easel.TextSequence(name='test',
                                sequence=seq)]).digitize(alphabet)
        hmm,_,_=ph.plan7.Builder(alphabet).build_msa(msa,ph.plan7.Background(alphabet))
        hmm.accession='PF99999.1'
        hmm.cutoffs.gathering=(20,20)
        with gzip.open(self.tmp/'test.hmm.gz','wb') as f:
            hmm.write(f)
        self.cfg.pfam=str(self.tmp/'test.hmm.gz')
        self.cfg.db=self.cfg.meta=''
        rows,_=engine.analyze(self.cfg,self.tmp)
        self.assertEqual(rows[0].domains,['Pfam:PF99999'])
        self.assertEqual(rows[1].domains,[])

    def test_swissprot(self):
        p=self.tmp/'uniprot_sprot.dat.gz'
        with gzip.open(p,'wt',encoding='utf-8') as f:
            f.write('ID   EXAMPLE\nAC   A00000; DEMO_01;\nDE   RecName: Full=Example {ECO:0000000};\nDR   GO; GO:0003674; F:test; IEA:Test.\n//\n')
        self.cfg.meta=str(p)
        rows,_=engine.analyze(self.cfg,self.tmp)
        self.assertEqual(rows[0].product,'Example')
        self.assertEqual(rows[0].go,['GO:0003674'])
        self.assertEqual(rows[1].product,'Synthetic example B')
