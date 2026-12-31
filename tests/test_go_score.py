from pathlib import Path
import tempfile
import unittest
from anno import engine, go_score as go, representative as rep

P,A,B,C,F = (f'GO:{n:07}' for n in range(1,6))


class ScoringTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.obo = self.folder/'go-basic.obo'
        def node(term,body=''):
            return f'[Term]\nid: {term}\nnamespace: molecular_function\n{body}\n\n'
        self.obo.write_text(node(P)+node(A,'is_a: '+P)+node(B,'relationship: part_of '+P)
                    +node(C,f'is_a: {B}\nis_a: {A}\nalt_id: GO:3333333')
                    +node(F,'is_obsolete: true'))
        self.graph = go.Ontology(self.obo)
        self.links = self.folder/'pfam2go'
        self.links.write_text('Pfam:PF99999 family > GO:example ; '+A+'\n')

    def test_strict_threshold_and_support(self):
        scores = go.select({'x':(55,[(A,'EXP'),(A,'IDA')])},['Pfam:PF99999'],
                           self.graph,go.links(self.links,self.graph))
        self.assertEqual((scores[0].support,scores[0].donors),(1,1))
        self.assertEqual(go.selected(scores,'a'),[])
        self.assertEqual(go.selected(scores,'b'),[A])

    def test_consensus(self):
        donors = {str(i):(70,[(A,'IEA')]) for i in range(3)}
        scores = go.select(donors,[],self.graph,{})
        self.assertEqual(go.selected(scores,'a'),[])
        self.assertEqual(go.selected(scores,'b'),[A])
        self.assertEqual(scores[0].score_b,59)

    def test_ontology(self):
        self.assertEqual(self.graph.ancestors(C),{P,A,B})
        scores = go.select({'x':(70,[('GO:3333333','IDA'),(F,'EXP'),(P,'IEA')])},[],self.graph,{})
        self.assertEqual(go.selected(scores,'a'),[C])
        self.assertEqual(next(e.children for e in scores if e.term==P),0)
        scores = go.select({'x':(70,[(P,'IEA'),(B,'IEA'),(A,'IEA')])},[],self.graph,{})
        self.assertEqual(go.selected(scores,'a'),[P])

    def test_representative_ranking_and_evidence(self):
        def hit(bits,span=100):
            return (90,dict(bitscore=bits,qstart=1,sstart=1,qend=span,send=span,
                            qlen=100,slen=100,evalue='1e-40'))
        group={'first':hit(100),'near':hit(99),'low':hit(94)}
        context={'first':('1',set()),'near':('2',{'Pfam:PF99999'}),'low':('2',set())}
        taxa={'1':('Euk','Plants'),'2':('Euk','Animals')}
        meta={'first':('Test',[(C,'IDA')]),'near':('Example',[(A,'EXP'),(P,'IEA')]),
              'low':('Example',[(B,'IEA')])}
        ranks=rep.rank(group,meta,context,taxa,'2')
        self.assertEqual([h.selected for h in ranks],[False,True,False])
        self.assertFalse(ranks[2].eligible)
        self.assertTrue(rep.rank(group,meta,context,taxa,'')[0].selected)
        data=rep.evidence(ranks[1],group,meta,context,['Pfam:PF99999'],self.graph,go.links(self.links,self.graph))
        self.assertEqual([e.term for e in data],[P,A])
        self.assertEqual((data[1].support,data[1].others,data[1].level),(1,2,'corroborated'))
        other=rep.evidence(ranks[1],group,meta,context,['Pfam:PF88888'],self.graph,{})
        self.assertTrue(all('disjoint_Pfam' in e.flags and e.level=='review' for e in other))
        self.assertEqual([e.term for e in other],[P,A])
        group['first']=hit(100,40)
        self.assertTrue(rep.rank(group,meta,context,taxa,'')[1].selected)
        group['first']=hit(100)
        meta['first']=('Uncharacterized protein',[(C,'EXP')])
        self.assertTrue(rep.rank(group,meta,context,taxa,'')[1].selected)
        group['near']=hit(94)
        self.assertTrue(rep.rank(group,meta,context,taxa,'2')[0].selected)

    def test_default_and_sidecars(self):
        cfg=engine.Config('q',meta=str(self.folder/'x.dat'))
        self.assertEqual((cfg.policy,cfg.obo,cfg.pfam2go),('d',str(self.obo),str(self.links)))
        manual=engine.Config('q',meta=cfg.meta,obo='elsewhere')
        self.assertEqual(manual.obo,'elsewhere')
        self.assertFalse(engine.Config('q',policy='',meta=cfg.meta).obo)

    def test_distinct_taxa_and_same_aspect(self):
        self.graph.namespace[B]='biological_process'
        top=rep.ObservedHit('a',True,110,1e-60,100,100,'1','Alpha',True,False)
        def run(entries,ec='EXP',provider='Test',pf=False):
            meta={'a':('Alpha',[(A,ec)])}
            context={'a':('1',set())}
            for i,(taxon,t) in enumerate(entries):
                meta[i]=('Beta',[(t,'IDA')])
                context[i]=(taxon,set())
            return rep.evidence(top,meta,meta,context,['pf'] if pf else [],self.graph,{'pf':{A}},
                                fixed_go=[A],providers={('a',A):{provider}})[0]
        self.assertEqual(run([('1',A),('2',B),('',A)]).level,'no_comparator')
        e=run([('2',A),('2',A),('2',C),('3',C)])
        self.assertEqual((e.direct_taxa,e.descendant_only_taxa,e.comparable_taxa,e.level),(1,1,2,'supported'))
        pair=[('2',A),('3',A)]
        self.assertEqual(run(pair).level,'corroborated')
        self.assertEqual(run(pair,'IEA','Test',True).level,'corroborated')
        e=run(pair,'IEA','InterPro',True)
        self.assertTrue(e.pfam_overlap)
        self.assertEqual(e.level,'supported')
        self.assertEqual(run([('2',P)]).level,'single')
        self.assertEqual(run([('2',P),('3',P),('4',P)]).flags,'no_other_support')
        self.assertEqual(run(pair+[(str(x),P) for x in range(4,7)]).level,'supported')

    def test_published_metrics_and_anchor_effect(self):
        h=dict(qstart=1,qend=60,qlen=100,sstart=1,send=60,slen=100,pident=40,sseqid='a')
        meta={'a':('A',[(A,'IDA')]),'b':('B',[(A,'EXP'),(C,'EXP')])}
        def score(pool):
            item=rep.TopSupport(A,'a','IDA',1,1,'','unknown','supported','','MF',1,0,1,'Test',False)
            rep.add_literature_metrics([item],h,pool,meta,self.graph)
            return item
        e=score({'a':100,'b':50,'c':50})
        self.assertEqual((e.diamond_score,e.diamond_score_without_top),(.75,.5))
        self.assertTrue(e.pannzer2_alignment)
        h['send']=59
        self.assertFalse(score({'a':100}).pannzer2_alignment)
        self.assertIsNone(score({'a':100}).diamond_score_without_top)
        self.assertIsNone(score({}).diamond_score)
        self.assertEqual(score({'b':50}).diamond_score_without_top,1.)

    def test_fixed_top_and_secondary_only_hits(self):
        primary=self.folder/'top.tsv'
        support=self.folder/'support.tsv'
        def row(q,acc,length=100):
            return f'{q}\t{acc}\t88\t{length}\t0\t0\t1\t{length}\t1\t{length}\t1e-10\t200\t100\t100'
        primary.write_text(row('q','original',29)+'\n'+row('duplicate','original')+'\n')
        support.write_text(''.join(row(q,acc)+'\t85\n' for q,acc in [
            ('q','other'),('duplicate','original'),('duplicate','other'),
            ('duplicate','other'),('no_top','other')]))
        meta=self.folder/'example.dat'
        meta.write_text(f'ID   X\nAC   original;\nDR   GO; {A}; F:direct; IDA:Test.\n//\n'
                        f'ID   Y\nAC   other;\nDR   GO; {C}; F:child; EXP:Test.\n//\n')
        cfg=engine.Config('query',policy='d',meta=str(meta),obo=str(self.obo),pfam2go=str(self.links))
        records={q:engine.Record(q,engine.Mapping(),hit='original',product='Original name',go=[A,F])
                 for q in ('q','duplicate')}
        records['no_top']=engine.Record('no_top',engine.Mapping())
        report={}
        rep.assess_top(primary,support,records,cfg,report,lambda *args:None,lambda:False)
        for q in ('q','duplicate'):
            r=records[q]
            self.assertEqual((r.hit,r.product,r.go),('original','Original name',[A,F]))
            self.assertEqual([s.term for s in r.scores],[A,F])
            self.assertEqual((r.scores[0].support,r.scores[0].others),(1,1))
            self.assertIn('check_GO',r.scores[1].flags)
            self.assertEqual(r.scores[0].provider,'Test')
            self.assertEqual(r.scores[0].diamond_score_without_top,1.)
            self.assertFalse(r.ranking[0].contributes_vote)
        self.assertIn('short_alignment',records['q'].scores[0].flags)
        self.assertFalse(records['no_top'].available)
        self.assertEqual(report['scoring']['absent_from_support'],1)
        self.assertEqual(report['scoring']['support_without_top'],1)

    def test_offline_engine_and_export(self):
        import pyhmmer as ph
        src = engine.ROOT/'examples'
        seq = next(engine.read_fasta(src/'proteins.faa'))[1]
        alphabet=ph.easel.Alphabet.amino()
        msa=ph.easel.TextMSA(name='test',sequences=[ph.easel.TextSequence(name='query',sequence=seq)]).digitize(alphabet)
        hmm,_,_=ph.plan7.Builder(alphabet).build_msa(msa,ph.plan7.Background(alphabet))
        hmm.accession='PF99999.1'
        hmm.cutoffs.gathering=(20,20)
        hp=self.folder/'test.hmm'
        with hp.open('wb') as f:
            hmm.write(f)
        meta=self.folder/'sample.dat'
        meta.write_text(f'ID   DEMO\nAC   DEMO_01;\nDE   RecName: Full=Example;\nOC   Eukaryota; Example.\nOX   NCBI_TaxID=42;\nDR   GO; {A}; F:test; IDA:Test.\n//\n')
        cfg=engine.Config(str(src/'proteins.faa'),str(src/'genes.gff3'),str(src/'reference.faa'),
                          str(meta),str(hp),2,'a',str(self.obo),str(self.links))
        for mode in ('a','b','c'):
            cfg.policy=mode
            if mode=='c':
                cfg.taxid='42'
            rows,report=engine.analyze(cfg,self.folder)
            self.assertEqual(rows[0].go,[A])
            self.assertTrue(rows[0].scores[0].pfam)
            self.assertEqual(report.get('reused_hits',False),mode!='a')
            rows[0].accepted=True
            folder,count=engine.export(self.folder,rows,report)
            self.assertEqual(count,1)
            self.assertIn('GO-'+mode.upper(),(folder/'annotated.gff3').read_text())
            self.assertIn('IDA',(folder/'go_scores.tsv').read_text())
            if mode=='c':
                self.assertIn('DEMO_01',(folder/'hit_ranking.tsv').read_text())
                self.assertEqual(rows[0].ranking[0].proximity,1)
        cfg.taxid='99999'
        with self.assertRaisesRegex(ValueError,'TaxID'):
            engine.analyze(cfg,self.folder)
        cfg.taxid=cfg.policy=''
        original,_=engine.analyze(cfg,self.folder)
        cfg.policy='d'
        rows,report=engine.analyze(cfg,self.folder)
        self.assertEqual(report['options'][0],'--sensitive')
        self.assertEqual(report['support_search']['options'][0],'--more-sensitive')
        for r,old in zip(rows,original,strict=True):
            for field in ('hit','identity','coverage','evalue','product','go','domains','mapping'):
                self.assertEqual(getattr(r,field),getattr(old,field))
        rows[0].accepted=True
        folder,n=engine.export(self.folder,rows,report)
        self.assertEqual(n,1)
        self.assertIn('GO-D',(folder/'annotated.gff3').read_text())
        self.assertIn('DEMO_01',(folder/'support_hits.tsv').read_text())
        self.assertIn('IDA',(folder/'go_scores.tsv').read_text())

        # 0.7 import uses a single, normalized multi-hit source.
        from anno import projects
        cfg.external=str(self.folder/report['support_search']['hits_cache'])
        cfg.db=''
        cfg.source='external'
        imported,run=engine.analyze(cfg,self.folder)
        self.assertTrue(imported[0].scores)
        self.assertEqual(imported[0].go,rows[0].go)
        self.assertEqual(imported[0].hit,rows[0].hit)
        self.assertIn('external-TSV',imported[0].method)
        dest=self.folder/'review.annostudio'
        projects.save(dest,imported,run,{})
        restored,details,_,_,_,tmp=projects.load(dest)
        self.addCleanup(tmp.cleanup)
        self.assertEqual(imported,restored)
        self.assertEqual(engine.export(self.folder,restored,details)[1],0)
