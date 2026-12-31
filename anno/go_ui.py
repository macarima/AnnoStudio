"""Interactive GO tools for the offline desktop review table."""
from pathlib import Path
from dataclasses import replace
from PySide6.QtCore import Qt,QAbstractTableModel,QModelIndex,QSortFilterProxyModel
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QDialog,QTableView,QPlainTextEdit,QHBoxLayout,QVBoxLayout,QFormLayout,
    QComboBox,QLineEdit,QFileDialog,QMessageBox,QCheckBox,QSpinBox,QDoubleSpinBox,QAbstractItemView)
from .ui import button, label, row, tr, FileEdit, caption
from . import go_tools as go

def note(text):
    w=label(text,'small')
    w.setWordWrap(True)
    return w


class Form(QDialog):
    def __init__(self,main,title,desc):
        super().__init__(main)
        self.setWindowTitle(title)
        self.setMinimumWidth(620)
        self.box=QVBoxLayout(self)
        self.box.setContentsMargins(22,20,22,20)
        self.box.setSpacing(13)
        self.box.addWidget(label(title,'title'))
        self.box.addWidget(note(desc))
        self.form=QFormLayout()
        self.form.setSpacing(10)
        self.box.addLayout(self.form)
        self.box.addStretch()

    def path(self,name,pattern,default=''):
        field=FileEdit()
        field.setText(str(default))
        field.setClearButtonEnabled(True)
        field.setPlaceholderText(pattern)
        def browse():
            p,_=QFileDialog.getOpenFileName(self,name,'',f'{name} ({pattern});;All (*)')
            if p:
                field.setText(p)
        self.form.addRow(name,row(field,button('…',browse)))
        return field

    def finish(self,text):
        apply=button(text,self.accept,'main')
        apply.setDefault(True)
        self.box.addLayout(row(None,button(tr('취소','Cancel'),self.reject),apply))
        return self.exec()


class Data(QAbstractTableModel):
    def __init__(self,result):
        super().__init__()
        self.rows=result.rows
        self.keys=result.columns

    def rowCount(self,parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self,parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.keys)

    def headerData(self,i,d,role):
        if role==Qt.DisplayRole:
            if d==Qt.Vertical:
                return i+1
            k=self.keys[i]
            return {'aspect':tr('부문','Aspect'),'term':tr('용어','Term'),'added':tr('추가','Added'),
                'removed':tr('제외','Removed'),'proteins':tr('단백질 수','Proteins'),'percent':'%',
                'pass':tr('유의','Significant'),'study_IDs':tr('대상 ID','Study IDs'),
                'added_GO':tr('추가 GO','Added GO'),'removed_GO':tr('제외 GO','Removed GO')}.get(k,k)

    def data(self,index,role):
        if not index.isValid():
            return
        x=self.rows[index.row()][index.column()]
        if role==Qt.UserRole:
            return x
        if role in (Qt.DisplayRole,Qt.ToolTipRole):
            if isinstance(x,float):
                return format(x,'.5g') if role==Qt.DisplayRole else repr(x)
            if self.keys[index.column()]=='pass':
                return '✓' if x else ''
            return str(x)[:290] if role==Qt.DisplayRole else str(x)[:900]
        if role==Qt.TextAlignmentRole and isinstance(x,(float,int)):
            return Qt.AlignRight|Qt.AlignVCenter
        if role==Qt.ForegroundRole and self.keys[index.column()] in ('GO','added_GO'):
            return QColor('#0a7266')


class Filter(QSortFilterProxyModel):
    term=''
    passed=False
    def filterAcceptsRow(self,i,parent):
        r=self.sourceModel().rows[i]
        return (not self.passed or r[-2]) and (not self.term or any(self.term in str(x).casefold() for x in r))


class View(QDialog):
    def __init__(self,main,kind,result,preview=False):
        super().__init__(main)
        self.resize(1110,655)
        self.setWindowTitle({'interpro':'InterProScan','slim':'GO Slim','enrichment':'GO enrichment'}[kind])
        box=QVBoxLayout(self)
        box.setContentsMargins(20,18,20,18)
        box.setSpacing(10)
        a=result.info
        if kind=='interpro':
            title=tr('병합 미리보기','Merge preview') if preview else tr('병합 결과','Merge report')
            desc=tr("XML 일치 {matched:,}개 · 미포함 {missing:,}개 · GO 최초 부여 {first:,}개 · 추가 {added:,}쌍 · 제거 {removed:,}쌍 · 유효하지 않은 XML GO {skipped:,}쌍 · 재채택 필요 {recheck:,}개",
                    "XML matched {matched:,} · missing {missing:,} · first GO {first:,} · added {added:,} · removed {removed:,} · excluded XML pairs {skipped:,} · recheck {recheck:,}")
            if not a['raw_pairs']:
                desc+=tr('  ⚠ XML에 GO가 없습니다. InterPro ID만 가져옵니다.','  ⚠ No GO in XML. Importing InterPro IDs only.')
        elif kind=='slim':
            title='GO Slim  ·  '+a['subset']
            desc=tr('단백질 {proteins:,}개 중 {mapped:,}개 연결 · 미연결 {unmatched:,}개 · {groups:,}개 범주 · 범주별 중복 ID 제외',
                    '{mapped:,} of {proteins:,} proteins mapped · {unmatched:,} unmatched · {groups:,} groups · unique IDs per group')
        else:
            title='GO enrichment  ·  Fisher'
            desc=tr('대상 n = {study:,} · 배경 N = {background:,} · 검정 {tests:,}개 · FDR ≤ {alpha} 통과 {significant:,}개\nk, K는 대상과 배경에서 해당 GO가 있는 수입니다. 전체 검정에 BH 보정을 적용합니다.',
                    'Study n = {study:,} · Background N = {background:,} · {tests:,} tests · {significant:,} at FDR ≤ {alpha}\nk and K count term members in study and background. BH correction covers all tested terms.')
        box.addWidget(label(title,'title'))
        box.addWidget(note(desc.format(**a)))
        if kind=='enrichment':
            box.addWidget(note(tr('사용 단위','Unit')+'  '+a['unit']+'    ·    GO  '+a['ontology']+
                               (tr('    ·    비교 모드 (조절 관계 포함)','    ·    Comparison with regulatory links') if a['comparison']
                                else '    ·    is_a + part_of' if a['propagate'] else tr('    ·    직접 GO','    ·    Direct GO'))))
        elif kind=='slim' and a['comparison']:
            box.addWidget(note(tr('Generic 비교 모드 · 조절 관계 포함','Generic comparison · includes regulatory links')))
        search=QLineEdit()
        search.setPlaceholderText(tr('GO, 용어 또는 ID 검색','Search GO, term or ID'))
        search.setClearButtonEnabled(True)
        sig=QCheckBox(tr('유의한 항목만','Significant only'))
        sig.setVisible(kind=='enrichment')
        count=label('','small')
        box.addLayout(row(search,sig,count))
        self.data_model=Data(result)
        self.proxy=Filter(self)
        self.proxy.setSourceModel(self.data_model)
        self.proxy.setSortRole(Qt.UserRole)
        table=QTableView()
        self.table=table
        table.setModel(self.proxy)
        table.setAlternatingRowColors(True)
        table.setSelectionBehavior(QAbstractItemView.SelectRows)
        table.setSelectionMode(QAbstractItemView.SingleSelection)
        table.setShowGrid(False)
        table.verticalHeader().hide()
        table.verticalHeader().setDefaultSectionSize(30)
        table.setWordWrap(False)
        table.setSortingEnabled(True)
        table.sortByColumn(-1,Qt.AscendingOrder)
        for j,k in enumerate(result.columns):
            table.setColumnWidth(j,{'ID':136,'GO':118,'term':315,'aspect':73,'IDs':360,
                    'added_GO':225,'removed_GO':200,'InterPro':230,'XML_GO':230,'study_IDs':230,
                    'k':58,'n':62,'K':65,'N':76,'pass':90}.get(k,99))
        box.addWidget(table,1)
        details=QPlainTextEdit()
        details.setReadOnly(True)
        details.setFixedHeight(90)
        box.addWidget(details)
        def detail(idx):
            x=self.proxy.mapToSource(idx)
            details.setPlainText('   ·   '.join(f'{k}  {v}' for k,v in zip(result.columns,result.rows[x.row()])) if x.isValid() else '')
        def update():
            self.proxy.term=search.text().casefold().strip()
            self.proxy.passed=sig.isChecked()
            self.proxy.invalidateFilter()
            count.setText(f'{self.proxy.rowCount():,} / {len(result.rows):,}')
            if self.proxy.rowCount():
                table.selectRow(0)
            else:
                details.clear()
        table.selectionModel().currentChanged.connect(lambda idx,prev:detail(idx))
        search.textChanged.connect(update)
        sig.toggled.connect(update)
        update()
        def save():
            p,_=QFileDialog.getSaveFileName(self,'TSV',kind+'.tsv','TSV (*.tsv)')
            if p:
                try:
                    go.tsv(Path(p),result.columns,(result.rows[self.proxy.mapToSource(self.proxy.index(i,0)).row()] for i in range(self.proxy.rowCount())))
                except OSError as e:
                    QMessageBox.warning(self,'TSV',str(e))
        box.addLayout(row(button(tr('표시된 표 저장…','Save visible TSV…'),save),None,
                   button(tr('취소','Cancel') if preview else tr('닫기','Close'),self.reject),
                   *([button(tr('병합 적용','Apply merge'),self.accept,'main')] if preview else [])))

class Tools:
    def __init__(self,main):
        self.main=main
        self.open=button(('기존 결과 열기','Open results'),self.load)
        self.ipr=button('InterProScan XML',self.import_ipr)
        self.slim=button('GO Slim',self.summarize)
        self.enrich=button('GO enrichment',self.test)
        self.previous=QComboBox()
        self.previous.setMinimumContentsLength(11)
        self.previous.activated.connect(self.revisit)
        self.undo=button(('병합 취소','Undo merge'),self.rollback)
        self.bar=row(self.ipr,self.slim,self.enrich,None,self.previous,self.undo)
        self.reset()

    def reset(self):
        self.results={}
        self.original=None
        self.graph=None
        self.update()

    def update(self):
        self.previous.clear()
        self.previous.addItem(tr('결과 보기','Results'))
        for k in self.results:
            self.previous.addItem(dict(interpro='InterProScan',slim='GO Slim',enrichment='Enrichment')[k],k)
        self.previous.setVisible(bool(self.results))
        self.undo.setVisible(self.original is not None)
        self.ipr.setEnabled(self.original is None)

    def load(self):
        m=self.main
        dlg=Form(m,tr('기존 결과 열기','Open results'),
          tr('FASTA만 열면 서열 검색 없이 XML을 병합할 수 있습니다. 기존 결과표를 함께 열면 기능명과 GO를 불러옵니다. 채택 상태와 신뢰도 점수는 복원하지 않습니다.',
             'Open just a FASTA to import XML without a search. An optional table supplies product names and GO. Decisions and confidence scores are not restored.'))
        fasta=dlg.path(tr('단백질 FASTA','Protein FASTA'),'*.faa *.fa *.fasta *.gz',m.files['fasta'].text())
        table=dlg.path(tr('기존 주석 · 선택','Annotations · optional'),'*.tsv *.annot *.annot.gz')
        gff=dlg.path(tr('GFF3 · 선택','GFF3 · optional'),'*.gff *.gff3 *.gz',m.files['gff'].text())
        dlg.box.addWidget(note(tr('annotations.tsv 또는 전체 프로젝트의 .annot를 사용하세요. .annot에 없는 ID는 GO 없음으로 집계합니다.',
                                 'Use annotations.tsv or a full .annot export. Missing IDs in .annot count as unannotated.')))
        if dlg.finish(tr('열기','Open')) and m.confirm():
            args=[w.text().strip() for w in (fasta,gff,table)]
            m.progress('check')
            cfg=m.config()
            ref=cfg.library.get('obo')
            m.launch(lambda w:go.load_base(*args,cancel=w.cancel.is_set,
                                           obo=cfg.obo if ref else '',reference=ref),'load')

    def revisit(self,index):
        k=self.previous.itemData(index)
        self.previous.setCurrentIndex(0)
        if k:
            View(self.main,k,self.results[k]).exec()

    def start(self,kind,func):
        m=self.main
        m.progress(kind)
        def task(w):
            cancel=w.cancel.is_set
            graph=self.graph or go.graph_for(m.report,cancel)
            return graph,func(m.model.rows,graph,cancel)
        m.launch(task,kind)

    def import_ipr(self):
        dlg=Form(self.main,'InterProScan XML',
            tr('단백질 XML의 ID와 서열을 FASTA와 대조합니다. 전체 표에 적용하고, 변경된 단백질의 채택을 해제합니다. 기존 Slim·검정 결과는 초기화됩니다.',
               'Check protein IDs and sequences against the FASTA. Apply to the full table. Changed rows need review again. Previous Slim and enrichment results will be cleared.'))
        file=dlg.path('InterProScan 5','*.xml *.xml.gz')
        mode=QComboBox()
        for k,a,b in [('union','기존 GO 보존 + IPR 추가','Keep existing GO and add IPR'),
                     ('fill','GO가 없는 단백질만 보완','Fill unannotated proteins only'),
                     ('compact','병합 후 상위 GO 정리','Merge and prune ancestors'),
                     ('replay','비교용 · 조절 관계 포함','Comparison · include regulatory links')]:
            mode.addItem(tr(a,b),k)
        dlg.form.addRow(tr('병합 방식','Mode'),mode)
        dlg.box.addWidget(note(tr('상위 GO 정리는 is_a와 part_of를 사용합니다. 비교용 방식은 조절 관계와 유효하지 않은 기존 GO도 정리합니다. 신뢰도는 병합 전 근거만 표시합니다.',
                                'Pruning uses is_a and part_of. Comparison also prunes regulatory links and invalid existing IDs. Confidence scores describe pre-merge evidence only.')))
        if dlg.finish(tr('병합 미리보기','Preview merge')):
            path=file.text().strip()
            key=mode.currentData()
            if not path:
                QMessageBox.warning(self.main,'XML',tr('XML을 선택하세요.','Choose an XML file.'))
                return
            self.start('interpro',lambda records,g,c:go.merge(records,self.main.report,path,g,key,c))

    def summarize(self):
        dlg=Form(self.main,'GO Slim',tr('전체 단백질의 GO를 요약합니다. 원본 주석과 GFF3는 유지됩니다.',
                                        'Summarize all protein candidates without changing GO annotations or GFF3.'))
        subsets=QComboBox()
        path=self.main.report['config'].get('obo') or go.BUILTIN
        choices={'goslim_generic'}
        try:
            with go.read_text(path) as f:
                for line in f:
                    if line.startswith('['):
                        break
                    if line.startswith('subsetdef: goslim_'):
                        choices.add(line.split()[1])
        except OSError as e:
            QMessageBox.warning(dlg,'GO',str(e))
            return
        for k in sorted(choices,key=lambda t:(t!='goslim_generic',t)):
            subsets.addItem(k.removeprefix('goslim_').replace('_',' ').title(),k)
        dlg.form.addRow(tr('요약 집합','Subset'),subsets)
        path=dlg.path(tr('사용자 집합 · 선택','Custom set · optional'),'*.obo *.txt *.gz')
        path.textChanged.connect(lambda s:subsets.setDisabled(bool(s.strip())))
        specific=QCheckBox(tr('원본 GO별 가장 구체적인 Slim만 표시','Most specific Slim terms per input GO'))
        compare=QCheckBox(tr('Generic 비교 모드 · 조절 관계 및 Slim 계층 정리',
                             'Generic comparison · regulatory links and Slim pruning'))
        def enable():
            allowed=subsets.currentData()=='goslim_generic' and not path.text().strip()
            compare.setEnabled(allowed)
            if not allowed:
                compare.setChecked(False)
            specific.setEnabled(not compare.isChecked())
        compare.toggled.connect(enable)
        path.textChanged.connect(enable)
        subsets.currentIndexChanged.connect(enable)
        specific.setChecked(True)
        dlg.form.addRow(specific)
        dlg.form.addRow(compare)
        dlg.box.addWidget(note(tr('사용자 집합은 Slim OBO 또는 한 줄에 하나씩 GO ID를 적은 파일입니다.',
                                 'A custom Slim accepts an OBO file or a list of GO IDs, one per line.')))
        if dlg.finish(tr('요약 실행','Summarize')):
            sub,leaf,custom=subsets.currentData(),specific.isChecked(),path.text().strip()
            compat=compare.isChecked()
            self.start('slim',lambda rs,g,c:go.slim(rs,g,sub,leaf,c,custom,compat))

    def test(self):
        m=self.main
        dlg=Form(m,'GO enrichment',tr('단측 Fisher 검정으로 과대표현된 GO를 찾습니다. 대상 ID는 배경의 부분집합이어야 합니다. 배경을 비우면 전체 FASTA를 사용합니다.',
                                     'One-sided Fisher test for over-representation. The study must be a subset of the background. Leave background empty for the full FASTA.'))
        targets=[]
        for ko,en in [('대상 ID','Study IDs'),('배경 ID','Background IDs')]:
            box=QPlainTextEdit()
            box.setPlaceholderText(tr('한 줄에 ID 하나씩','One ID per line'))
            box.setFixedHeight(82)
            def load(box=box):
                p,_=QFileDialog.getOpenFileName(dlg,'IDs','','Text (*.txt *.tsv *.list *.gz);;All (*)')
                if p:
                    try:
                        with go.read_text(p) as f:
                            box.setPlainText(f.read())
                    except (OSError,UnicodeError) as e:
                        QMessageBox.warning(dlg,'IDs',str(e))
            btn=button(tr('파일…','File…'),lambda checked=False,fn=load:fn())
            dlg.form.addRow(tr(ko,en),row(box,btn))
            targets.append(box)
        def visible():
            targets[0].setPlainText('\n'.join(m.proxy.index(i,1).data() for i in range(m.proxy.rowCount())))
        mark=button(tr('표시 중인 단백질을 대상으로','Use visible proteins as study'),visible)
        dlg.form.addRow(mark)
        mapping=dlg.path(tr('유전자 매핑 · 선택','Gene map · optional'),'*.tsv *.txt *.gz')
        mapping.textChanged.connect(lambda s:mark.setDisabled(bool(s.strip())))
        dlg.form.addRow(note(tr('기본 단위는 단백질입니다. 단백질 ID와 유전자 ID를 탭으로 구분한 매핑 파일을 쓰면 두 목록에 유전자 ID를 넣으세요.',
                                 'Default unit is protein. With a protein-to-gene TSV (no header), enter gene IDs in both lists.')))
        aspect=QComboBox()
        aspect.addItems([tr('전체 부문','All aspects'),'MF','BP','CC'])
        threshold=QSpinBox()
        threshold.setRange(1,len(m.model.rows))
        alpha=QDoubleSpinBox()
        alpha.setDecimals(4)
        alpha.setRange(.0001,1)
        alpha.setSingleStep(.01)
        alpha.setValue(.05)
        dlg.form.addRow('GO',row(aspect,label(tr('배경 최소 수','Min. count')),threshold,label('FDR'),alpha))
        prop=QCheckBox(tr('상위 GO 포함','Include ancestors')+'  (is_a, part_of)')
        prop.setChecked(True)
        ann=QCheckBox(tr('GO 보유 ID만','Annotated IDs only'))
        dlg.form.addRow(row(prop,ann))
        compare=QCheckBox(tr('비교 모드 · 조절 관계도 포함 (OmicsBox 4.2.6 대조용)',
                              'Comparison · include regulatory links (OmicsBox 4.2.6)'))
        prop.toggled.connect(lambda checked:compare.setEnabled(checked))
        prop.toggled.connect(lambda checked:None if checked else compare.setChecked(False))
        dlg.form.addRow(compare)
        if dlg.finish(tr('검정 실행','Run test')):
            a,b=[x.toPlainText() for x in targets]
            args=dict(aspect=['all','MF','BP','CC'][aspect.currentIndex()],min_count=threshold.value(),
                      alpha=alpha.value(),propagate=prop.isChecked(),annotated_only=ann.isChecked(),compare=compare.isChecked())
            path=mapping.text().strip()
            def test(rs,g,c):
                return go.enrich(rs,g,go.parse_ids(a),go.parse_ids(b) if b.strip() else None,
                                 genes=go.gene_map(path) if path else None,cancel=c,**args)
            self.start('enrichment',test)

    def swap(self,rows):
        m=self.main
        m.model.beginResetModel()
        m.model.rows=rows
        m.model.endResetModel()
        m.table.setColumnHidden(11,not any(r.interpro_ids for r in rows))
        m.table.setColumnHidden(12,not any(r.interpro_go for r in rows))
        m.filter()
        m.table.selectRow(0)
        m.describe()
        m.dirty=True
        m.open_dir.hide()

    def finish(self,kind,payload):
        self.graph,result=payload
        m=self.main
        if kind=='interpro':
            rows,result=result
            if not View(m,kind,result,True).exec():
                caption(m.status,('병합 취소됨','Merge cancelled'))
                return
            self.original=m.model.rows
            self.results.clear()
            self.swap(rows)
            m.report['interpro']=result.info
        self.results[kind]=result
        m.report['go_tools']={k:r.info for k,r in self.results.items()}
        m.dirty=True
        self.update()
        caption(m.status,('결과 저장 시 GO 분석 표도 함께 저장됩니다.','Export includes the GO analysis tables.'))
        if kind!='interpro':
            View(m,kind,result).exec()

    def rollback(self):
        m=self.main
        if QMessageBox.question(m,'InterProScan',tr('병합 이전 GO로 되돌리고 Slim과 검정을 초기화할까요? 변경된 행은 다시 채택해야 합니다.',
                'Restore previous GO and clear Slim and enrichment? Changed rows will need review again.'))!=QMessageBox.Yes:
            return
        restored=[]
        for old,r in zip(self.original,m.model.rows):
            same=(r.go==old.go and r.interpro_ids==old.interpro_ids)
            restored.append(replace(old,product=r.product,edited=r.edited,accepted=same and r.accepted))
        self.swap(restored)
        m.report.pop('interpro',None)
        m.report.pop('go_tools',None)
        self.reset()
        caption(m.status,('병합 전 GO로 복원했습니다.','Pre-merge GO restored.'))
