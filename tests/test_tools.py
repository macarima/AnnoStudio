import gzip
import json
from pathlib import Path
from math import comb
import tempfile
import unittest
from anno import go_tools as go, engine
from anno.gff import Mapping

A,B,C,D='GO:0000001','GO:0000002','GO:0000003','GO:0000004'
def xml(s='MATT',q='p1',t=B):
    return f'<protein-matches xmlns="urn:ipr" interproscan-version="5"><protein><sequence>{s}</sequence><xref id="{q}"/><matches><entry ac="IPR000001"><go-xref id="{t}"/><go-xref id="{t}"/></entry></matches></protein></protein-matches>'

class ToolsTest(unittest.TestCase):
    def setUp(self):
        d=tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.d=Path(d.name)
        self.fa=self.d/'p.faa'
        self.fa.write_text('>p1\nMATT*\n>p2\nMATT\n>p3\nCPPT\n>p4\nCPSA\n')
        self.p=self.d/'ipr.xml'
        self.p.write_text(xml())
        self.records,self.rep=go.load_base(self.fa)
        self.records[0].go=[A]
        self.records[0].accepted=True
        self.obo=self.d/'test.obo'
        def term(t,s):
            return f'[Term]\nid: {t}\nnamespace: biological_process\nname: Test\n{s}\n\n'
        self.obo.write_text(term(A,'subset: goslim_generic')+term(B,f'is_a: {A}\nsubset: goslim_generic\nalt_id: GO:0000100')+
                       term(C,f'relationship: regulates {B}')+term(D,'is_obsolete: true'))
        self.graph=go.Ontology(self.obo)

    def merge(self,mode='union'):
        return go.merge(self.records,self.rep,self.p,self.graph,mode)

    def test_modes_preserve_scores_and_input(self):
        rows,rs=self.merge()
        self.assertEqual(rows[0].go,[A,B])
        self.assertEqual(rs.info['missing'],3)
        self.assertEqual(rs.info['added'],1)
        self.assertFalse(rows[0].accepted)
        self.assertTrue(self.records[0].accepted)
        self.assertEqual(self.records[0].go,[A])
        self.assertEqual(self.merge('fill')[0][0].go,[A])
        self.assertEqual(self.merge('compact')[0][0].go,[B])
        self.p.write_text(xml(t=C))
        self.assertEqual(self.merge('compact')[0][0].go,[A,C])
        self.assertEqual(self.merge('replay')[0][0].go,[C])
        self.p.write_text(xml(t=D))
        self.assertEqual(self.merge()[1].info['skipped'],1)
        self.p.write_text(xml(t='GO:0000100'))
        self.assertEqual(self.merge()[0][0].go,[A,B])

    def test_xml_rejection(self):
        for text in [xml('AAAA'),xml(q='p0'),xml(t='bad'),'<wrong/>','<!DOCTYPE bad>'+xml(),
                     xml().replace('<sequence>','<sequence md5="000">'),
                     xml().replace('<matches>','<xref id="p1"/><matches>')]:
            self.p.write_text(text)
            with self.assertRaises(ValueError):
                self.merge()
        self.fa.write_text('>p1\nGGT\n')
        with self.assertRaises(ValueError):
            self.merge()
        self.assertEqual(self.records[0].go,[A])

    def test_gzip_multi_xref(self):
        self.p=self.d/'data.xml.gz'
        with gzip.open(self.p,'wt') as f:
            f.write(xml().replace('<matches>','<xref id="p2"/><matches>'))
        r,rs=self.merge()
        self.assertEqual((rs.info['first'],rs.info['matched']),(1,2))
        self.assertEqual(r[1].interpro_ids,['InterPro:IPR000001'])
        with self.assertRaises(InterruptedError):
            go.merge(r,self.rep,self.p,self.graph,cancel=lambda:True)

    def test_slim(self):
        self.records[0].go=[B]
        self.records[1].go=[A,B]
        self.records[2].go=[C]
        result=go.slim(self.records,self.graph)
        self.assertEqual(result.info['mapped'],2)
        self.assertEqual(result.rows[0][0],B)
        self.assertEqual(result.rows[0][3],2)
        self.assertEqual(go.slim(self.records,self.graph,specific=False).rows[0][3],2)
        p=self.d/'terms.txt';p.write_text(A)
        self.assertEqual(go.slim(self.records,self.graph,custom=str(p)).rows[0][0],A)
        self.assertEqual(self.records[0].go,[B])

    def test_regulatory_mode_is_opt_in(self):
        self.records[0].go=[C]
        plain=go.enrich(self.records,self.graph,['p1'])
        compat=go.enrich(self.records,self.graph,['p1'],compare=True)
        self.assertEqual([x[0] for x in plain.rows],[C])
        self.assertEqual({x[0] for x in compat.rows},{A,B,C})
        with self.assertRaises(ValueError):
            go.enrich(self.records,self.graph,['p1'],compare=True,propagate=False)
        self.assertEqual(go.enrich(self.records,self.graph,['p1']).rows,plain.rows)

    def test_population(self):
        self.records[0].go=[A,B]
        self.records[1].go=[B]
        self.records[2].go=[C]
        r=go.enrich(self.records,self.graph,['p1','p1','p2'])
        self.assertEqual(r.info['tests'],3)
        self.assertEqual(r.rows[0][3:7],(2,2,2,4))
        self.assertAlmostEqual(r.rows[0][8],1/6)
        self.assertAlmostEqual(r.rows[0][9],.25)
        self.assertEqual(r.rows[-1][8],1)
        m=dict(p1='g1',p2='g1',p3='g2',p4='g3')
        r=go.enrich(self.records,self.graph,['g1'],genes=m,annotated_only=True)
        self.assertEqual(r.rows[0][3:7],(1,1,1,2))
        r=go.enrich(self.records,self.graph,['p1'],['p1','p3','p4'])
        self.assertEqual(r.info['background'],3)
        for study,bg in [([],None),(['wrong'],None),(['p1'],['p2']),(['p1'],['p1']),(['p1'],['p1','wrong'])]:
            with self.assertRaises(ValueError):
                go.enrich(self.records,self.graph,study,bg)

    def test_hypergeom_all_small_tables(self):
        for N in range(2,19):
            for n in range(1,N):
                for K in range(N+1):
                    for k in range(max(0,n+K-N),min(K,n)+1):
                        expected=sum(comb(K,i)*comb(N-K,n-i) for i in range(k,min(n,K)+1))/comb(N,n)
                        self.assertAlmostEqual(go.fisher_over(N,n,K,k),expected,12)
        self.assertEqual(go.bh([.02,.02,1,.003]),[.08/3,.08/3,1,.012])

    def test_export_and_gff(self):
        cfg=engine.ROOT/'examples'
        rows,rep=go.load_base(cfg/'proteins.faa',cfg/'genes.gff3')
        g=go.graph_for(rep)
        rows,merge=go.merge(rows,rep,cfg/'synthetic.interpro.xml',g)
        rows[0].accepted=True
        extra={'interpro':merge,'slim':go.slim(rows,g),'enrichment':go.enrich(rows,g,{'PROT_A'})}
        dest,n=engine.export(self.d,rows,rep,extra)
        self.assertEqual(n,1)
        s=(dest/'annotated.gff3').read_text()
        self.assertIn('Dbxref=InterPro:IPR000000',s)
        self.assertIn('Ontology_term=GO:0005737',s)
        for name in ['annotations.annot','interpro_evidence.tsv','slim_mapping.tsv','slim.annot','enrichment.tsv','enrichment_sets.tsv']:
            self.assertTrue((dest/name).is_file(),name)
        for name in ['annotations.tsv','annotations.annot']:
            rs,_=go.load_base(cfg/'proteins.faa',table=dest/name)
            self.assertEqual([r.go for r in rs],[r.go for r in rows])
            self.assertFalse(any(r.accepted for r in rs))
