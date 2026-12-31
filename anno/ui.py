"""Qt front end. All analyses and exports run on a worker thread."""
import os
from pathlib import Path
import sys
import threading
import traceback

import psutil
from PySide6.QtCore import (Qt, QAbstractTableModel, QModelIndex, QSortFilterProxyModel,
                            QThread, Signal, QTimer, QStandardPaths, QSettings, QUrl, QTranslator, QLibraryInfo)
from PySide6.QtGui import QColor, QDesktopServices, QIcon
from PySide6.QtWidgets import (QApplication, QMainWindow, QWidget, QLabel, QLineEdit,
    QPushButton, QHBoxLayout, QVBoxLayout, QFormLayout, QFrame, QTableView,
    QMessageBox, QDialog, QFileDialog, QSpinBox, QComboBox, QProgressBar,
    QHeaderView, QStackedWidget, QAbstractItemView, QPlainTextEdit, QTableWidget, QTableWidgetItem)

from . import engine, __version__
from .gff import read_text, update_field


def tr(ko,en):
    return ko if KO else en


def state(r):
    return {'matched':tr('연결','Linked'), 'missing':tr('미연결','Unlinked'),
            'ambiguous':tr('모호','Ambiguous'),'none':'—'}[r.mapping.state]


def caption(widget, text):
    """Keep both strings on the widget, including formatted counts and status."""
    if isinstance(text, tuple):
        widget.setProperty('translations', list(text))
        text = tr(*text)
    widget.setText(text)


def label(text, style=''):
    w=QLabel()
    caption(w,text)
    w.setTextFormat(Qt.PlainText)
    if style:
        w.setObjectName(style)
    return w


class ActionButton(QPushButton):
    def sizeHint(self):
        size=super().sizeHint()
        padding=26 if self.objectName()=='dim' else 36
        size.setWidth(max(size.width(),self.fontMetrics().horizontalAdvance(self.text())+padding))
        return size


def button(txt, fn, style=''):
    b=ActionButton()
    caption(b,txt)
    b.setCursor(Qt.PointingHandCursor)
    b.clicked.connect(fn)
    if style:
        b.setObjectName(style)
    return b


def row(*items):
    lay=QHBoxLayout()
    lay.setSpacing(8)
    for w in items:
        if w is None:
            lay.addStretch()
        else:
            lay.addWidget(w)
    return lay


class FileEdit(QLineEdit):
    def dragEnterEvent(self,event):
        if event.mimeData().hasUrls():
            event.acceptProposedAction()
        else:
            super().dragEnterEvent(event)

    def dropEvent(self,event):
        urls=event.mimeData().urls()
        if urls and urls[0].isLocalFile():
            self.setText(urls[0].toLocalFile())
            event.acceptProposedAction()
        else:
            super().dropEvent(event)


class Results(QAbstractTableModel):
    def __init__(self):
        super().__init__()
        self.names=[('채택','Keep'),('단백질 ID','Protein ID'),'GFF3',('기능 후보','Product'),
                    'Hit','ID %','QCov %','E-value','GO','Pfam',('대상 ID','Target ID'),'InterPro','IPR GO']
        self.rows=[]

    def rowCount(self,parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self,parent=QModelIndex()):
        return len(self.names)

    def headerData(self,i,direction,role):
        if role==Qt.DisplayRole:
            if direction!=Qt.Horizontal:
                return i+1
            name=self.names[i]
            return tr(*name) if isinstance(name,tuple) else name

    def retranslate(self):
        self.headerDataChanged.emit(Qt.Horizontal,0,len(self.names)-1)
        if self.rows:
            self.dataChanged.emit(self.index(0,2),self.index(len(self.rows)-1,3),
                                  [Qt.DisplayRole,Qt.ToolTipRole])

    def data(self,index,role):
        if not index.isValid():
            return
        r=self.rows[index.row()]
        c=index.column()
        if c==0 and role==Qt.CheckStateRole and r.available:
            return Qt.Checked if r.accepted else Qt.Unchecked
        if c==2 and role==Qt.ForegroundRole:
            return QColor('#05786b' if r.mapping.state=='matched' else '#92541a')
        if role in (Qt.ToolTipRole,Qt.DisplayRole):
            return ['',r.query,state(r),r.product or ('—' if r.available else tr('미동정','Unknown')),
                    r.hit,r.identity,r.coverage,r.evalue,', '.join(r.go),
                    ', '.join(r.domains),r.mapping.target,', '.join(r.interpro_ids),', '.join(r.interpro_go)][c]

    def flags(self,index):
        v=super().flags(index)
        if index.isValid() and index.column()==0 and self.rows[index.row()].available:
            v |= Qt.ItemIsUserCheckable
        return v

    def setData(self,index,value,role):
        if index.isValid() and role==Qt.CheckStateRole and index.column()==0:
            r=self.rows[index.row()]
            if r.available:
                r.accepted=Qt.CheckState(value)==Qt.Checked
                self.dataChanged.emit(index,index,[role])
                return True
        return False


class Filter(QSortFilterProxyModel):
    term=''
    mode=0

    def filterAcceptsRow(self,i,parent):
        r=self.sourceModel().rows[i]
        if self.mode==5:
            if r.policy not in ('c','d') or not any(e.level=='review' for e in r.scores):
                return False
        elif self.mode and not [True,r.mapping.state=='matched',r.mapping.state in ('ambiguous','missing'),
                                not r.available,r.accepted][self.mode]:
            return False
        return not self.term or self.term in ' '.join([r.query,r.mapping.target,r.product,
                                                        r.hit,*r.go,*r.domains,*r.interpro_ids]).casefold()


class Worker(QThread):
    progress=Signal(str,int)
    def __init__(self,task):
        super().__init__()
        self.task=task
        self.result=self.error=None
        self.cancel=threading.Event()

    def run(self):
        try:
            self.result=self.task(self)
        except InterruptedError:
            self.error='cancel'
        except Exception as e:
            self.error=str(e) or repr(e)
            traceback.print_exc()


class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle('AnnoStudio   ·   '+__version__+'   ·   Preview 3')
        self.resize(1240,780)
        self.setMinimumSize(960,680)
        self.report=None
        self.job=None
        self.dirty=False
        self.output=None
        self.cache=Path(QStandardPaths.writableLocation(QStandardPaths.CacheLocation))/'search'
        center=QWidget()
        self.setCentralWidget(center)
        layout=QHBoxLayout(center)
        layout.setContentsMargins(0,0,0,0)
        layout.setSpacing(0)
        self.side=QFrame()
        self.side.setObjectName('side')
        self.side.setFixedWidth(310)
        layout.addWidget(self.side)
        left=QVBoxLayout(self.side)
        left.setContentsMargins(20,24,20,19)
        left.setSpacing(8)
        self.lang_button=button(('EN','한국어'),self.language,'dim')
        left.addLayout(row(label('AnnoStudio','brand'),None,self.lang_button))
        left.addWidget(label('LOCAL   /   CPU     ·     v'+__version__,'hint'))
        self.inputs=QWidget()
        left.addWidget(self.inputs,1)
        left=QVBoxLayout(self.inputs)
        left.setContentsMargins(0,0,0,0)
        left.setSpacing(8)
        left.addSpacing(7)
        left.addLayout(row(label(('01   입력 파일','01   Inputs'),'group'),None,
                           button(('예제 불러오기','Load example'),self.demo,'dim')))
        self.files={}
        self.file('fasta',('단백질 FASTA','Protein FASTA'),'*.faa *.fasta *.fa *.gz')
        self.file('gff',('GFF3  ·  선택','GFF3  ·  optional'),'*.gff3 *.gff *.gz')
        left.addSpacing(6)
        left.addWidget(label(('02   로컬 데이터베이스','02   Local databases'),'group'))
        self.file('db',('참조 단백질  ·  FASTA / DB','Reference proteins  ·  FASTA / DB'),'*.dmnd *.pin *.pal *.faa *.fa *.fasta *.gz')
        self.file('meta',('기능 매핑  ·  DAT 또는 TSV','Function mapping  ·  DAT or TSV'),'*.dat *.dat.gz *.tsv *.tsv.gz')
        self.files['meta'].setToolTip('Swiss-Prot DAT   /   TSV (id, product, go)')
        self.file('pfam','PyHMMER  ·  Pfam-A','*.hmm *.hmm.gz')
        self.demo_policy=None
        self.go_options=button('',self.edit_policy,'dim')
        self.set_policy(engine.DEFAULT_POLICY,{})
        self.files['meta'].textChanged.connect(self.leave_demo)
        left.addWidget(self.go_options)
        left.addStretch()
        self.cpu=QSpinBox()
        self.cpu.setRange(1,os.cpu_count() or 1)
        self.cpu.setValue(min(8,max(1,(os.cpu_count() or 2)//2)))
        left.addLayout(row(label(('CPU 스레드','CPU threads')),None,self.cpu))
        self.start=button(('분석 시작','Run analysis'),self.run_analysis,'main')
        self.start.setMinimumHeight(41)
        left.addWidget(self.start)
        right=QVBoxLayout()
        right.setContentsMargins(24,24,24,16)
        right.setSpacing(12)
        layout.addLayout(right,1)
        from .go_ui import Tools
        self.go=Tools(self)
        self.save=button(('결과 저장…','Export…'),self.export,'main')
        self.open_dir=button(('결과 폴더','Show output'),self.reveal)
        self.open_dir.hide()
        self.save.setEnabled(False)
        right.addLayout(row(label(('기능 주석 검토','Review annotations'),'title'),None,self.go.open,self.open_dir,self.save))
        from .workspace import Workspace
        self.workspace=Workspace(self,right)
        self.summary=label(('오프라인 분석   /   DIAMOND blastp  +  PyHMMER','Offline analysis   /   DIAMOND blastp  +  PyHMMER'),'small')
        self.summary.setWordWrap(True)
        right.addWidget(self.summary)
        self.pages=QStackedWidget()
        right.addWidget(self.pages,1)
        empty=QFrame()
        empty.setObjectName('panel')
        self.pages.addWidget(empty)
        em=QVBoxLayout(empty)
        em.setContentsMargins(26,20,26,20)
        em.addStretch()
        for txt,style in [
            (('단백질에서 기능 주석까지','From proteins to functional annotations'),'title'),
            (('기본 D 방식에는 단백질 FASTA, 참조 DB, Swiss-Prot DAT, Pfam-A가 필요합니다. GO 설정에서 GO OBO와 Pfam2GO를 확인하세요. 합성 예제는 최상위 1개로 실행됩니다.',
             'Default D requires a protein FASTA, reference DB, Swiss-Prot DAT and Pfam-A. Check GO OBO and Pfam2GO in GO settings. The synthetic example uses Top hit.'),'small'),
            (('1    서열 검색 및 도메인 탐색','1    Search sequences and domains'),'step'),
            (('2    기능 후보와 GFF3 연결 확인','2    Review evidence and GFF3 links'),'step'),
            (('3    선택한 주석을 새 파일로 저장','3    Write selected annotations to a new file'),'step')]:
            msg=label(txt,style)
            msg.setWordWrap(True)
            em.addWidget(msg)
        intro=label(('기존 결과 열기에서 FASTA와 .annot 또는 annotations.tsv를 열면 InterProScan XML, GO Slim, GO enrichment를 바로 사용할 수 있습니다.',
                     'Open results with a FASTA and optional .annot or annotations.tsv for InterProScan XML, GO Slim and GO enrichment.'),'small')
        intro.setWordWrap(True)
        em.addWidget(intro)
        em.addSpacing(20)
        em.addLayout(row(button(('합성 예제로 시작','Try synthetic data'),self.demo,'main'),None))
        em.addStretch()
        review=QWidget()
        self.pages.addWidget(review)
        rv=QVBoxLayout(review)
        rv.setContentsMargins(0,0,0,0)
        rv.setSpacing(9)
        rv.addLayout(self.go.bar)
        self.find=QLineEdit()
        self.find.setClearButtonEnabled(True)
        self.mode=QComboBox()
        self.translate_filters()
        rv.addLayout(row(self.find,self.mode,button(('보이는 후보 채택','Keep visible'),lambda:self.bulk(True)),
                          button(('해제','Uncheck'),lambda:self.bulk(False))))
        self.model=Results()
        self.proxy=Filter()
        self.proxy.setSourceModel(self.model)
        self.table=QTableView()
        self.table.setModel(self.proxy)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(34)
        self.table.horizontalHeader().setMinimumSectionSize(36)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        for i,w in enumerate([51,132,93,216,123,65,78,100,145,155,125,180,180]):
            self.table.setColumnWidth(i,w)
        rv.addWidget(self.table,1)
        self.model.dataChanged.connect(self.refresh_counts)
        self.table.doubleClicked.connect(self.edit)
        self.find.textChanged.connect(self.filter)
        self.mode.currentIndexChanged.connect(self.filter)
        self.detail=label('','small')
        self.detail.setWordWrap(True)
        self.detail.setTextInteractionFlags(Qt.TextSelectableByMouse)
        rv.addWidget(self.detail)
        self.table.selectionModel().currentChanged.connect(self.describe)
        self.compare_go=button(('GO 근거 비교','Compare GO evidence'),self.show_scores)
        self.compare_go.hide()
        rv.addLayout(row(button(('기능명 편집','Edit product'),self.edit),self.compare_go,
                         button(('GFF3 변경 미리보기','Preview GFF3 changes'),self.preview),None))
        self.note=label('','small')
        self.note.setWordWrap(True)
        rv.addWidget(self.note)
        self.bar=QProgressBar()
        self.bar.setRange(0,0)
        self.bar.setFixedHeight(5)
        self.bar.hide()
        right.addWidget(self.bar)
        self.status=label(('준비됨   ·   파일을 왼쪽 입력란에 끌어 놓을 수 있습니다.',
                             'Ready   ·   Drop files into the corresponding fields.'),'small')
        self.status.setWordWrap(True)
        self.memory=label('','small')
        self.stop=button(('작업 취소','Cancel'),self.interrupt)
        self.stop.hide()
        right.addLayout(row(self.status,None,self.memory,self.stop))
        self.timer=QTimer(self)
        self.timer.timeout.connect(self.measure)
        self.timer.start(1300)
        self.measure()
        from .library_ui import restore_default
        restore_default(self.workspace)

    def set_policy(self,mode,paths):
        self.demo_policy=None
        self.policy=mode
        self.go_paths=paths if mode else {}
        caption(self.go_options,{'':('GO 설정  ·  최상위 1개','GO settings  ·  Top hit'),
                'a':('GO 설정  ·  A  공개 규칙','GO settings  ·  A  Published rule'),
                'b':('GO 설정  ·  B  합의 + Pfam','GO settings  ·  B  Consensus + Pfam'),
                'c':('GO 설정  ·  C  대표 hit','GO settings  ·  C  Representative'),
                'd':('GO 설정  ·  D  Top 1 + 근거','GO settings  ·  D  Top 1 + evidence')}[mode])
        self.modified()

    def edit_policy(self):
        dialog=QDialog(self)
        dialog.setWindowTitle(tr('GO 주석 방식','GO annotation policy'))
        dialog.setMinimumWidth(540)
        lay=QVBoxLayout(dialog)
        choice=QComboBox()
        choice.addItems([tr('기존 방식  ·  최상위 1개','Original  ·  Top hit'),
            tr('A  ·  Blast2GO 공개 규칙 기반','A  ·  Based on published Blast2GO rules'),
            tr('B  ·  A + 다중 hit 합의 및 Pfam 근거','B  ·  A + hit consensus and Pfam support'),
            tr('C  ·  대표 hit의 GO 유지 및 근거 확인','C  ·  Keep representative GO terms and review support'),
            tr('D  ·  Top 1 + GO별 근거 평가 (기본)','D  ·  Top 1 with GO evidence (default)')])
        choices=('', 'a','b','c','d')
        choice.setCurrentIndex(choices.index(self.policy))
        lay.addWidget(choice)
        msg=label('','small')
        def explain(i):
            descriptions=[
                tr('최상위 hit 하나에서 기능명과 GO를 가져옵니다.','Use the top hit for the product and GO terms.'),
                tr('상위 20개의 GO 근거와 계층 구조를 평가합니다.','Score GO evidence and hierarchy across up to 20 hits.'),
                tr('A 점수에 다른 hit의 지지와 Pfam 근거를 반영합니다.','Add hit consensus and Pfam evidence to A.'),
                tr('상위 20개 중 대표 hit를 선택하고 GO별 근거를 표시합니다.','Select a representative from up to 20 hits and show support for each GO term.'),
                tr('Top 1의 기능명과 GO를 유지합니다. 논문 기반 지표와 자체 검토 분류를 함께 표시합니다.',
                   'Keep Top 1 products and GO terms. Show literature-based metrics and exploratory review labels separately.')]
            msg.setText(descriptions[i]+(tr(' 참조 DB, Swiss-Prot DAT, Pfam-A가 필요합니다.',
                ' Requires a reference DB, Swiss-Prot DAT and Pfam-A.') if i else ''))
        choice.currentIndexChanged.connect(explain)
        explain(choice.currentIndex())
        msg.setWordWrap(True)
        msg.setMinimumHeight(4*msg.fontMetrics().lineSpacing()+6)
        lay.addWidget(msg)
        fields={}
        folder=Path(self.files['meta'].text() or self.files['db'].text()).parent
        for key,name in [('obo','go-basic.obo'),('pfam2go','pfam2go')]:
            path=folder/name
            line=FileEdit()
            line.setText(self.go_paths.get(key,str(path) if path.is_file() else ''))
            fields[key]=line
            def browse(checked=False,field=line,title=name):
                picked,_=QFileDialog.getOpenFileName(dialog,title,str(folder))
                if picked:
                    field.setText(picked)
            lay.addLayout(row(label(name),line,button('…',browse)))
            line.setEnabled(bool(choice.currentIndex()))
            choice.currentIndexChanged.connect(lambda i,field=line:field.setEnabled(bool(i)))
        tax=QLineEdit(self.go_paths.get('taxid',''))
        tax.setPlaceholderText(tr('선택 사항 · 비워 두면 계통 점수 제외','Optional · leave blank to omit taxonomic proximity'))
        tax_label=label(('C  ·  입력 종 TaxID','C  ·  Query TaxID'))
        lay.addLayout(row(tax_label,tax))
        def show_tax(i):
            tax.setVisible(choices[i]=='c')
            tax_label.setVisible(choices[i]=='c')
        choice.currentIndexChanged.connect(show_tax)
        show_tax(choice.currentIndex())
        lay.addLayout(row(None,button(('취소','Cancel'),dialog.reject),
                              button(('적용','Apply'),dialog.accept,'main')))
        if dialog.exec():
            mode=choices[choice.currentIndex()]
            paths={k:w.text().strip() for k,w in fields.items()}
            if mode=='c':
                paths['taxid']=tax.text().strip()
            self.set_policy(mode,paths)

    def show_representative(self,r):
        dlg=QDialog(self)
        dlg.setWindowTitle(r.query+'  ·  GO '+r.policy.upper())
        dlg.resize(1120 if r.policy=='d' else 960,650)
        lay=QVBoxLayout(dlg)
        def grid(cols,rows):
            table=QTableWidget(len(rows),len(cols))
            table.setHorizontalHeaderLabels(cols)
            table.setEditTriggers(QAbstractItemView.NoEditTriggers)
            table.setAlternatingRowColors(True)
            table.verticalHeader().hide()
            for i,vals in enumerate(rows):
                for j,v in enumerate(vals):
                    item=QTableWidgetItem(v)
                    item.setToolTip(v)
                    table.setItem(i,j,item)
            table.resizeColumnsToContents()
            for i in range(len(cols)):
                table.setColumnWidth(i,min(380,table.columnWidth(i)+8))
            lay.addWidget(table,1)
        if r.policy=='d':
            lay.addWidget(label(('기존 Top 1 유지  ·  보조 hit는 GO 검토에만 사용',
                                 'Original Top 1 retained  ·  Other hits provide evidence only'),'step'))
            grid(['Hit',tr('역할','Role'),'Bits','E-value','QCov %','SCov %','TaxID',tr('기능명','Product')],
                 [[h.accession,'Top 1' if h.primary else tr('보조 근거','Support') if h.contributes_vote
                   else tr('유효 GO 없음','No usable GO'),f'{h.bits:g}',f'{h.evalue:g}',
                   f'{h.qcov:.1f}',f'{h.scov:.1f}',h.taxid,h.product] for h in r.ranking])
        else:
            lay.addWidget(label(('대표 hit 선택  ·  최고 비트 점수의 95% 이상에서 선택',
                                 'Representative hit  ·  Candidates within 5% of the best bit score'),'step'))
            grid(['Hit',tr('선택 점수','Rank score'),'Bits','E-value','QCov %','SCov %','TaxID',
                  tr('공통 계통','Shared lineage'),tr('기능명','Product')],
                 [[('✓ ' if h.selected else '')+h.accession,f'{h.score:.2f}' if h.eligible else '—',
                   f'{h.bits:g}',f'{h.evalue:g}',f'{h.qcov:.1f}',f'{h.scov:.1f}',h.taxid,
                   h.shared_lineage or '—',h.product] for h in r.ranking])
        names={'no_comparator':tr('비교 자료 없음','No comparator'),
               'review':tr('검토 필요','Review'),'corroborated':tr('복수 근거','Corroborated'),
               'supported':tr('추가 지지','Supported'),'single':tr('단일 출처','Single source'),
               'unknown':tr('비교 불가','Unknown'),'shared':tr('공통 도메인','Shared'),
               'disjoint':tr('공통 없음','Disjoint'),'check_GO':tr('GO 확인','Check GO'),
               'short_alignment':tr('부분 정렬','Partial alignment'),
               'disjoint_Pfam':tr('공통 Pfam 없음','No shared Pfam'),
               'no_other_support':tr('다른 hit 지지 없음','No other support'),
               'generic_name':tr('기능명 불명확','Generic name'),
               'check_evidence':tr('근거 코드 확인','Check evidence code')}
        heading=(('GO별 근거  ·  논문 기반 지표와 자체 검토 분류','GO evidence  ·  Published metrics and exploratory labels')
                 if r.policy=='d' else ('GO별 근거  ·  지지 수에서 대표 hit 제외','GO evidence  ·  Support excludes the representative hit'))
        lay.addWidget(label(heading if r.scores else ('대표 hit에 연결된 GO가 없습니다.','No GO terms on the representative hit.'),'step'))
        cols=['GO',tr('판정','Status'),tr('근거','Evidence'),tr('다른 hit 지지','Other hits'),
              'Pfam2GO','Pfam',tr('검토 사유','Flags')]
        if r.policy=='d':
            cols[1]=tr('검토 분류(실험적)','Review (exploratory)')
            cols[3]=tr('직접 / 비교 TaxID','Exact / eligible TaxIDs')
            cols.extend([tr('하위만','Descendant only'),tr('분야','Aspect'),tr('GO 출처','GO provider')])
            cols[1:1]=['DiamondScore',tr('Top 1 제외','Excl. Top 1')]
            if r.scores:
                check=tr('충족','Pass') if r.scores[0].pannzer2_alignment else tr('미충족','Below cutoff')
                lay.addWidget(label(tr('Top 1  ·  PANNZER2 정렬 기준 (동일도 ≥40%, 양쪽 범위 ≥60%)  ·  ',
                                       'Top 1  ·  PANNZER2 alignment (identity ≥40%, both coverages ≥60%)  ·  ')+check,'small'))
                lay.addWidget(label(('DiamondScore는 보조 검색에서 GO를 지지하는 비트 점수의 비율입니다. 정답 확률을 뜻하지 않습니다.',
                                     'DiamondScore is the fraction of bits supporting a term in the second search. It does not estimate correctness.'),'small'))
            lay.addWidget(label(('같은 GO 분야에서 Top 1과 다른 TaxID만 집계합니다. * 표시는 Pfam과 출처가 겹칠 수 있습니다.',
                                 'Counts use other TaxIDs in the same GO aspect. * indicates possible Pfam source overlap.'),'small'))
        rows=[]
        for e in r.scores:
            vals=[e.term,names[e.level],e.code,f'{e.support}/{e.others}' if e.others else '—',e.pfam or '—',
                  names[e.domain_match],', '.join(names[f] for f in e.flags.split(',') if f)]
            if r.policy=='d':
                vals[3]=f'{e.direct_taxa}/{e.comparable_taxa}' if e.comparable_taxa else '—'
                if e.pfam_overlap:
                    vals[4]+=' *'
                vals.extend([str(e.descendant_only_taxa),e.aspect,e.provider or '—'])
                vals[1:1]=['—' if score is None else f'{score:.3f}'
                           for score in (e.diamond_score,e.diamond_score_without_top)]
            rows.append(vals)
        grid(cols,rows)
        foot=row(None,button(('닫기','Close'),dlg.accept))
        if r.policy=='d':
            foot.insertWidget(0,button(('판정 기준과 문헌','Methods and sources'),self.show_methods,'dim'))
        lay.addLayout(foot)
        dlg.exec()

    def show_methods(self):
        dlg=QDialog(self)
        dlg.setWindowTitle(tr('D  ·  판정 기준과 문헌','D  ·  Methods and sources'))
        dlg.resize(690,480)
        lay=QVBoxLayout(dlg)
        info=QPlainTextEdit()
        info.setReadOnly(True)
        info.setPlainText(tr("""논문에서 가져온 지표

DiamondScore · DeepGOPlus 식 (3) · doi 10.1093/bioinformatics/btz595
보조 검색 최대 20개(E ≤ 0.001)에서 동일 GO 또는 하위 GO가 있는 hit의 비트 점수 합을 전체 비트 점수 합으로 나눕니다. 같은 GO 분야의 is_a, part_of만 따릅니다. ‘Top 1 제외’는 같은 계산에서 원래 접근번호를 뺀 자체 지표입니다. 계산이 불가능하면 —로 표시합니다.

PANNZER2 · doi 10.1093/nar/gky350
Top 1의 동일도 ≥40%, 질의와 대상 정렬 범위 각각 ≥60%인지 확인합니다. 정렬 조건만 적용합니다.

AnnoStudio의 실험적 검토 분류

보조 hit 중 길이 ≥33, E < 10⁻⁶인 정렬에서 Top 1과 다른 TaxID를 같은 GO 분야별로 한 번씩 셉니다.
복수 근거 · 두 TaxID 이상이 직접 일치하고 그 비율이 50% 이상이며, Top 1 실험 근거 또는 출처 중복을 걸러낸 Pfam2GO 연결이 있습니다.
추가 지지 · 그 밖의 직접, 하위 GO 또는 Pfam2GO 지지가 있습니다.
단일 출처 · 비교할 TaxID가 있지만 추가 지지가 없습니다.
비교 자료 없음 · 비교할 TaxID도 추가 지지도 없습니다.
검토 필요 · 정렬 범위 50% 미만, 공통 Pfam 없음, 3개 이상 TaxID에서 지지 없음, 불명확한 기능명 또는 GO·근거 코드 문제가 있으면 우선 표시합니다.

모든 분류에서 Top 1의 기능명과 GO를 유지합니다. 각 분류는 정답 확률을 나타내지 않습니다.""",
        """Metrics adapted from publications

DiamondScore · DeepGOPlus Eq. (3) · doi 10.1093/bioinformatics/btz595
Sum the bit scores of hits with the term or a descendant and divide by the total bit score of up to 20 hits (E ≤ 0.001). We follow is_a and part_of in the same GO aspect. Excl. Top 1 repeats this calculation without the original accession. A dash means unavailable.

PANNZER2 · doi 10.1093/nar/gky350
Check Top 1 identity ≥40% and both query and target coverage ≥60%. Only the alignment criteria are used.

Exploratory AnnoStudio review labels

Count each other TaxID once per GO aspect after filtering for length ≥33 and E < 10⁻⁶.
Corroborated · Direct matches in at least two TaxIDs and at least 50% of eligible TaxIDs, plus experimental Top 1 evidence or a Pfam2GO link screened for source overlap.
Supported · Other direct, descendant or qualifying Pfam2GO support.
Single source · Other comparable TaxIDs, no additional support.
No comparator · No comparable TaxIDs or additional support.
Review · Overrides other labels for coverage below 50%, disjoint Pfam sets, no support from three or more TaxIDs, generic names or GO/evidence code issues.

All labels retain the original Top 1 product and GO terms. They do not estimate the probability of correctness."""))
        lay.addWidget(info)
        lay.addLayout(row(None,button(('닫기','Close'),dlg.accept)))
        dlg.exec()

    def show_scores(self):
        r=self.current()
        if r is None:
            return
        if r.policy in ('c','d'):
            return self.show_representative(r)
        dlg=QDialog(self)
        dlg.setWindowTitle(r.query+'  ·  GO A / B')
        dlg.resize(920,520)
        lay=QVBoxLayout(dlg)
        lay.addWidget(label(('✓ 최종 선택  ·  점수 기준 > 55  ·  지지 수는 GO가 있는 단백질 기준',
                             '✓ Selected  ·  Score threshold > 55  ·  Support among GO donors'),'small'))
        table=QTableWidget(len(r.scores),9)
        table.setHorizontalHeaderLabels(['GO','A','B',tr('직접 점수','Direct'),tr('하위 GO','Children'),
             tr('지지','Support'),'Pfam2GO',tr('근거','Evidence'),tr('출처','Source')])
        table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        table.setAlternatingRowColors(True)
        table.verticalHeader().hide()
        for i,e in enumerate(sorted(r.scores,key=lambda e:(not (e.keep_a or e.keep_b),e.term))):
            vals=[e.term,('✓ ' if e.keep_a else '')+f'{e.score_a:.2f}',('✓ ' if e.keep_b else '')+f'{e.score_b:.2f}',
                  f'{e.direct:.2f}',str(e.children),f'{e.support}/{e.donors}',e.pfam,e.code,e.source]
            for j,v in enumerate(vals):
                table.setItem(i,j,QTableWidgetItem(v))
        table.resizeColumnsToContents()
        lay.addWidget(table)
        lay.addLayout(row(None,button(('닫기','Close'),dlg.accept)))
        dlg.exec()

    def file(self,key,txt,pattern):
        line=FileEdit()
        line.setPlaceholderText(pattern)
        line.setClearButtonEnabled(True)
        line.textChanged.connect(self.modified)
        self.files[key]=line
        self.inputs.layout().addWidget(label(txt,'caption'))
        self.inputs.layout().addLayout(row(line,button('…',lambda:self.pick(key,txt,pattern),'dim')))

    def pick(self,key,txt,pattern):
        if isinstance(txt,tuple):
            txt=tr(*txt)
        all_files=tr('모든 파일','All files')
        path,_=QFileDialog.getOpenFileName(self,txt,'',f'{txt} ({pattern});;{all_files} (*)')
        if path:
            self.files[key].setText(path)

    def modified(self):
        if self.report:
            caption(self.status,('입력이 바뀌었습니다. 현재 표와 저장은 직전 분석 기준입니다.',
                                'Inputs changed. Review and export still refer to the last run.'))

    def translate_filters(self):
        self.find.setPlaceholderText(tr('ID, 기능, GO, Pfam 검색','Search ID, product, GO, Pfam'))
        choices=[tr('전체','All'),tr('연결 성공','Linked'),tr('ID 확인 필요','Unresolved'),
                 tr('미동정','Unknown'),tr('채택됨','Accepted')]
        if self.report and self.report['config'].get('policy') in ('c','d'):
            choices.append(tr('GO 검토 필요','GO review flags'))
        while self.mode.count()>len(choices):
            self.mode.removeItem(self.mode.count()-1)
        for i,text in enumerate(choices):
            if i==self.mode.count():
                self.mode.addItem(text)
            else:
                self.mode.setItemText(i,text)

    def language(self):
        app=QApplication.instance()
        apply_language(app,not KO)
        app.preferences.setValue('lang','ko' if KO else 'en')
        for widget in self.findChildren(QLabel)+self.findChildren(QPushButton):
            pair=widget.property('translations')
            if pair:
                widget.setText(tr(*pair))
        self.translate_filters()
        self.model.retranslate()
        self.go.update()

    def demo(self):
        self.workspace.reset()
        previous=self.demo_policy or (self.policy,self.go_paths)
        self.set_policy('',{})
        for k,name in zip(self.files,['proteins.faa','genes.gff3','reference.faa','functions.tsv','']):
            self.files[k].setText(str(engine.ROOT/'examples'/name) if name else '')
        self.demo_policy=previous
        caption(self.status,('합성 예제 준비 완료   ·   분석 시작을 누르세요.',
                              'Synthetic data ready   ·   Click Run analysis.'))

    def leave_demo(self):
        if self.demo_policy:
            self.set_policy(*self.demo_policy)

    def measure(self):
        p=psutil.Process()
        try:
            rss=p.memory_info().rss
            self.memory.setText(f'App RAM  {rss/2**20:,.0f} MB')
        except (OSError,psutil.Error):
            pass

    def config(self):
        files={k:w.text().strip() for k,w in self.files.items()}
        if self.workspace.opts.get('source')=='external':
            files['db']=''
        cfg=engine.Config(**files,**self.workspace.opts,threads=self.cpu.value(),
                          policy=self.policy,**self.go_paths)
        if self.workspace.active:
            from .library import paths
            root,record=self.workspace.active
            cfg.library={k:record['assets'][k] for k,p in paths(root,record).items() if getattr(cfg,k)==p}
        return cfg

    def progress(self,key,count=0):
        messages={'blast':('NCBI BLAST+ 검색','Running NCBI BLAST+'),
                  'import_hits':('검색 결과 확인','Reading search alignments'),
                  'interpro':('InterProScan XML 검증 및 병합','Validating InterProScan XML'),
                  'slim':('GO Slim 요약','Mapping GO Slim'),
                  'enrichment':('GO 과대표현 검정','Testing GO enrichment'),'check':('입력 파일 확인','Checking input files'),'map':('GFF3 ID 연결','Mapping GFF3 IDs'),
                  'index':('참조 DB 생성','Indexing reference proteins'),
                  'search':('DIAMOND 서열 검색','Running DIAMOND blastp'),
                  'support_search':('보조 hit 검색','Searching for supporting hits'),
                  'support_metadata':('보조 hit 근거 확인','Checking evidence from other hits'),
                  'metadata':('기능 정보 연결','Linking descriptions'),
                  'scoring':('GO 근거 비교','Scoring GO evidence'),
                  'pfam':('Pfam 도메인 검색','Scanning Pfam domains'),'export':('저장 및 검증','Saving and validating')}
        if self.job and self.job.cancel.is_set():
            return
        suffix='…'+(f'   {count:,}' if count else '')
        ko,en=messages[key]
        caption(self.status,(ko+suffix,en+suffix))

    def launch(self,task,kind):
        if self.job:
            return
        self.workspace.panel.setEnabled(False)
        self.go.open.setEnabled(False)
        self.inputs.setEnabled(False)
        self.pages.setEnabled(False)
        self.save.setEnabled(False)
        self.stop.setVisible(kind!='export')
        self.stop.setEnabled(True)
        self.bar.show()
        self.kind=kind
        self.job=Worker(task)
        self.job.progress.connect(self.progress)
        self.job.finished.connect(self.done)
        self.job.start()

    def interrupt(self):
        if self.job:
            self.job.cancel.set()
            self.stop.setEnabled(False)
            caption(self.status,('취소 중…','Cancelling…'))

    def confirm(self):
        return not self.dirty or QMessageBox.question(self,'AnnoStudio',
            tr('저장하지 않은 검토 결과가 있습니다. 계속할까요?','There are unsaved changes. Continue?'))==QMessageBox.Yes

    def run_analysis(self):
        cfg=self.config()
        if not self.confirm():
            return
        if cfg.meta and not (cfg.db or cfg.external):
            QMessageBox.warning(self,'AnnoStudio',tr('기능 매핑에는 서열 검색 결과가 필요합니다.',
                                                  'A mapping table requires a reference or hits.'))
            return
        self.progress('check')
        self.launch(lambda w:engine.analyze(cfg,self.cache,lambda k,n=0:w.progress.emit(k,n),
                                           w.cancel.is_set),'search')

    def done(self):
        job,self.job=self.job,None
        self.workspace.panel.setEnabled(True)
        self.go.open.setEnabled(True)
        self.inputs.setEnabled(True)
        self.pages.setEnabled(True)
        self.stop.hide()
        self.bar.hide()
        job.deleteLater()
        self.save.setEnabled(bool(self.report))
        if job.error or job.cancel.is_set():
            if job.cancel.is_set() or job.error=='cancel':
                caption(self.status,('취소됨','Cancelled'))
            else:
                caption(self.status,('작업 실패','Failed'))
                QMessageBox.warning(self,'AnnoStudio',job.error)
            return
        if self.kind in ('interpro','enrichment','slim'):
            self.go.finish(self.kind,job.result)
            return
        if self.kind=='pack_faa':
            folder,n=job.result
            caption(self.status,(f'FASTA {n:,}개 저장  ·  {folder.name}',f'Exported {n:,} proteins  ·  {folder.name}'))
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))
            return
        self.dirty=False
        if self.kind=='project_save':
            caption(self.status,('프로젝트 저장 완료  ·  '+job.result.name,'Project saved  ·  '+job.result.name))
            return
        if self.kind=='export':
            self.output,n=job.result
            self.open_dir.show()
            caption(self.status,(f'저장 완료   ·   GFF3 변경 {n:,}행',f'Exported   ·   {n:,} GFF3 rows changed'))
            self.reveal()
            return
        self.go.reset()
        if self.kind=='load':
            self.files['fasta'].setText(job.result[1]['config']['fasta'])
            self.files['gff'].setText(job.result[1]['config']['gff'])
        self.open_dir.hide()
        self.pages.setCurrentIndex(1)
        self.find.clear()
        self.mode.setCurrentIndex(0)
        self.model.beginResetModel()
        self.workspace.save.setEnabled(True)
        self.workspace.plot.setEnabled(True)
        self.model.rows,self.report=job.result[:2]
        self.compare_go.setVisible(bool(self.report['config'].get('policy')))
        self.model.endResetModel()
        self.table.setColumnHidden(11,not any(r.interpro_ids for r in self.model.rows))
        self.table.setColumnHidden(12,not any(r.interpro_go for r in self.model.rows))
        self.translate_filters()
        self.save.setEnabled(True)
        self.table.selectRow(0)
        self.refresh_counts()
        self.describe()
        warn=self.report['query_replacements']
        filename=Path(self.report["config"]["fasta"]).name
        caption(self.status,(
            f'분석 완료   ·   {filename}'+(f'   ·   비표준 문자 {warn}개를 X로 대체' if warn else ''),
            f'Complete   ·   {filename}'+(f'   ·   {warn} characters replaced with X' if warn else '')))

        if self.kind=='search' and 'hit_import' in self.report:
            info=self.report['hit_import']
            seen=info.get('queries_in_xml',info['queries_with_hits'])
            n=info['queries_total']-seen
            if n:
                caption(self.status,(f'결과에 없는 ID {n:,}개  ·  일치 없음 또는 일부 결과 누락 여부를 확인하세요.',
                                     f'{n:,} IDs absent from results. Check for missing records or no hits.'))
        if self.kind=='project_load':
            self.workspace.restore(job.result)

    def filter(self):
        self.proxy.term=self.find.text().casefold().strip()
        self.proxy.mode=self.mode.currentIndex()
        self.proxy.invalidateFilter()
        self.refresh_counts()
        self.describe()

    def refresh_counts(self,first=None,last=None,roles=None):
        # A language switch only updates display text. It is not a data edit.
        if roles and Qt.CheckStateRole not in roles:
            return
        if first is not None:
            self.dirty=True
        records=self.model.rows
        counts=[sum(r.available for r in records), sum(r.mapping.state=='matched' for r in records),
                sum(r.accepted for r in records),sum(r.accepted and r.mapping.state=='matched' for r in records)]
        found,linked,keep,written=counts
        caption(self.summary,(
            f'단백질 {len(records):,}   /   후보 {found:,}   /   GFF3 연결 {linked:,}   /   채택 {keep:,}   /   표시 {self.proxy.rowCount():,}',
            f'{len(records):,} proteins   /   {found:,} candidates   /   {linked:,} linked   /   {keep:,} accepted   /   {self.proxy.rowCount():,} shown'))
        if self.report and self.report['config']['gff']:
            caption(self.note,(f'GFF3 반영 대상 {written:,}개   ·   미연결·모호한 ID는 결과표에만 남습니다.',
                                 f'{written:,} eligible for GFF3   ·   Unresolved IDs stay in the table only.'))
        else:
            caption(self.note,('GFF3가 없어 결과표와 분석 기록만 저장합니다.','No GFF3. Table and run log only.'))

    def current(self):
        idx=self.proxy.mapToSource(self.table.currentIndex())
        return self.model.rows[idx.row()] if idx.isValid() else None

    def describe(self):
        r=self.current()
        self.compare_go.setEnabled(bool(r and (r.scores or r.ranking)))
        self.detail.setText('   ·   '.join(filter(None,[r.query,r.mapping.target,r.method,', '.join(r.go),
                                 ', '.join(r.domains),', '.join(r.interpro_ids)]))[:320] if r else '')

    def edit(self,*args):
        r=self.current()
        if not r:
            return
        from PySide6.QtWidgets import QInputDialog
        txt,ok=QInputDialog.getText(self,r.query,tr('기능명','Product'),text=r.product)
        if ok and txt.strip()!=r.product:
            r.product=txt.strip()
            r.edited=True
            r.accepted=False
            self.notify()

    def bulk(self,value):
        for i in range(self.proxy.rowCount()):
            r=self.model.rows[self.proxy.mapToSource(self.proxy.index(i,0)).row()]
            r.accepted=value and r.available
        self.notify()

    def notify(self):
        self.model.dataChanged.emit(self.model.index(0,0),self.model.index(len(self.model.rows)-1,10),[])
        self.filter()

    def preview(self):
        src=self.report['config']['gff']
        targets={n:r for r in self.model.rows if r.accepted and r.mapping.state=='matched' for n in r.mapping.rows}
        if not targets:
            QMessageBox.information(self,'GFF3',tr('연결된 기능 후보를 먼저 채택하세요.','Accept linked candidates first.'))
            return
        lines=[]
        try:
            if engine.digest(src)!=self.report['sha256']['gff']:
                raise ValueError(tr('원본 GFF3 변경 감지. 다시 분석하세요.','GFF3 has changed. Run again.'))
            with read_text(src) as f:
                for n,line in enumerate(f,1):
                    if n in targets:
                        attr=line.rstrip('\r\n').split('\t')[-1]
                        lines.append(f"{n}   |   {targets[n].query}\n−  {attr}\n+  {update_field(attr,targets[n])}")
                        if len(lines)==50:
                            break
        except (OSError,ValueError) as e:
            QMessageBox.warning(self,'GFF3',str(e))
            return
        dlg=QDialog(self)
        dlg.setWindowTitle(tr('GFF3 변경 미리보기 · 처음 50행','GFF3 preview · first 50 rows'))
        dlg.resize(800,460)
        text=QPlainTextEdit()
        text.setReadOnly(True)
        text.setPlainText('\n\n'.join(lines))
        QVBoxLayout(dlg).addWidget(text)
        dlg.exec()

    def export(self):
        if self.report['config']['gff'] and not any(r.accepted and r.mapping.state=='matched' for r in self.model.rows):
            if QMessageBox.question(self,'GFF3',tr('GFF3에 반영할 항목이 없습니다. 원본 사본과 표를 저장할까요?',
                    'No eligible GFF3 updates. Save an unchanged copy and the table?'))!=QMessageBox.Yes:
                return
        folder=QFileDialog.getExistingDirectory(self,tr('저장할 상위 폴더','Select output parent folder'))
        if folder:
            self.progress('export')
            self.launch(lambda w:engine.export(folder,self.model.rows,self.report,self.go.results),'export')

    def reveal(self):
        if self.output:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.output)))

    def closeEvent(self,event):
        if self.job:
            self.interrupt()
            event.ignore()
        elif not self.confirm():
            event.ignore()


def apply_language(app,korean):
    global KO
    KO=korean
    if KO:
        app.installTranslator(app.qt_ko)
    else:
        app.removeTranslator(app.qt_ko)


def create(settings=None):
    app=QApplication.instance() or QApplication(sys.argv)
    app.setOrganizationName('AnnoStudio')
    app.setApplicationName('AnnoStudio 0.7')
    app.preferences=settings if settings is not None else QSettings()
    app.qt_ko=QTranslator(app)
    app.qt_ko.load('qtbase_ko',QLibraryInfo.path(QLibraryInfo.TranslationsPath))
    apply_language(app,app.preferences.value('lang','ko')=='ko')
    app.setStyle('Fusion')
    app.setStyleSheet((engine.ROOT/'anno'/'style.qss').read_text(encoding='utf-8'))
    return app
