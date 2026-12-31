"""Project, search and local reference actions for the main window."""
from pathlib import Path
import json
from PySide6.QtWidgets import (QApplication,QWidget,QVBoxLayout,QComboBox,QSpinBox,
                               QLineEdit,QFileDialog,QMessageBox,QInputDialog)
from . import engine, projects, search_io
from .go_ui import Form,note
from .ui import tr,caption,button,row,label


class Workspace:
    def __init__(self,m,layout):
        self.m=m
        self.prefs=QApplication.instance().preferences
        self.temp=None
        self.active=None
        self.opts={}
        self.panel=QWidget()
        bar=QVBoxLayout(self.panel)
        bar.setContentsMargins(0,0,0,0)
        self.save=button(('프로젝트 저장','Save project'),self.save_project)
        self.plot=button(('그림 및 표','Figures and tables'),self.publish,'main')
        self.engine=button('',self.configure)
        self.reset()
        self.save.setEnabled(False)
        self.plot.setEnabled(False)
        bar.addLayout(row(button(('프로젝트 열기','Open project'),self.open_project),self.save,None,self.plot))
        bar.addLayout(row(self.engine,button(('DB 관리','Databases'),self.databases),
                          button(('FASTA 내보내기','Export FASTA'),self.fasta),None))
        layout.addWidget(self.panel)

    def reset(self):
        self.set_source({})

    def set_source(self,opts):
        self.opts=opts
        name={'diamond':'DIAMOND','blastp':'NCBI BLAST+','external':tr('외부 결과','External')}[opts.get('source','diamond')]
        caption(self.engine,('검색 설정  ·  '+('외부 결과' if opts.get('source')=='external' else name),
                             'Search  ·  '+('External' if opts.get('source')=='external' else name)))
        self.m.files['db'].setEnabled(opts.get('source')!='external')
        self.engine.setToolTip(opts.get('external',''))
        self.m.modified()

    def configure(self):
        m=self.m
        d=Form(m,tr('검색 설정','Search settings'),tr(
          '외부 결과는 원본 단백질 FASTA와 함께 사용합니다. GO 매핑은 DAT 또는 TSV를 지정하세요. D의 보조 근거는 해당 검색에 포함된 hit로 제한됩니다.',
          'External results need the original protein FASTA. Use DAT or TSV to map GO. D uses only hits available in that search for support.'))
        mode=QComboBox()
        keys=['diamond','blastp','external']
        mode.addItems(['DIAMOND blastp','NCBI BLAST+ blastp',tr('외부 BLASTp / DIAMOND','External BLASTp / DIAMOND')])
        mode.setCurrentIndex(keys.index(self.opts.get('source','diamond')))
        d.form.addRow(tr('검색 엔진','Engine'),mode)
        file=d.path('XML / TSV','*.xml *.tsv *.txt *.gz *.m8',self.opts.get('external',''))
        exe=QLineEdit(self.prefs.value('blast_bin',''))
        exe.setPlaceholderText(tr('자동 검색 또는 bin 폴더','Automatic or bin folder'))
        def browse():
            path=QFileDialog.getExistingDirectory(d,'BLAST+ bin')
            if path:
                exe.setText(path)
        d.form.addRow('BLAST+ bin',row(exe,button('…',browse)))
        expect=QLineEdit(str(self.opts.get('expect',1e-5)))
        d.form.addRow('Top hit E-value ≤',expect)
        limit=QSpinBox()
        limit.setRange(1,10000)
        limit.setValue(self.opts.get('limit',20))
        d.form.addRow('Max target sequences',limit)
        fields={}
        for k in ('word_size','threshold','window_size','matrix'):
            w=QLineEdit(self.opts.get(k,''))
            w.setPlaceholderText(tr('BLAST+ 기본값','BLAST+ default'))
            d.form.addRow(k,w)
            fields[k]=w
        msg=note('')
        d.box.addWidget(msg)
        def toggle():
            i=mode.currentIndex()
            d.form.setRowVisible(1,i==2)
            d.form.setRowVisible(2,i==1)
            for j in range(4,9):
                d.form.setRowVisible(j,i==1)
            d.form.setRowVisible(3,i!=0)
            d.adjustSize()
            file.setEnabled(i==2)
            expect.setEnabled(i!=0)
            for w in (exe,limit,*fields.values()):
                w.setEnabled(i==1)
            msg.setText([tr('기존 DIAMOND 검색 규칙을 유지합니다.','Uses the original DIAMOND settings.'),
              tr('참조 FASTA 또는 .pin 파일을 왼쪽 DB 입력란에 지정하세요.','Choose a reference FASTA or .pin in the side panel.'),
              tr('XML outfmt 5, TSV 12열 또는 + qlen slen [positive]. A–D에는 XML 또는 15열 TSV가 필요합니다.',
                 'XML outfmt 5 or TSV with 12 columns + optional qlen slen [positive]. A–D need XML or 15 columns.')][i])
        mode.currentIndexChanged.connect(toggle)
        toggle()
        if not d.finish(tr('적용','Apply')):
            return
        while True:
            try:
                i=mode.currentIndex()
                opts={}
                if i:
                    opts=dict(source=keys[i],expect=float(expect.text()))
                    if not 0<opts['expect']<1e100:
                        raise ValueError('E-value')
                if i==2:
                    opts['external']=file.text().strip()
                    if not Path(opts['external']).is_file():
                        raise ValueError('XML / TSV')
                if i==1:
                    opts.update(blast_bin=exe.text().strip(),limit=limit.value())
                    for k,w in fields.items():
                        val=w.text().strip()
                        if val and k!='matrix':
                            num=float(val) if k=='threshold' else int(val)
                            if not (2 if k=='word_size' else 0)<=num<1e8:
                                raise ValueError(k)
                        opts[k]=val
                    search_io.executable('blastp',opts['blast_bin'])
                    self.prefs.setValue('blast_bin',opts['blast_bin'])
                self.set_source(opts)
                return
            except (OSError,ValueError) as e:
                QMessageBox.warning(d,'AnnoStudio',str(e))
            if not d.exec():
                return

    def databases(self):
        from .library_ui import Library
        Library(self).exec()

    def custom_databases(self):
        m=self.m
        d=Form(m,tr('로컬 DB 관리','Local databases'),tr(
            '설치한 데이터베이스를 이름과 버전으로 등록하세요. FASTA 색인은 분석할 때 자동 생성됩니다.',
            'Register local files by name and release. Reference FASTA indexes are built on the first search.'))
        stored=json.loads(self.prefs.value('db_profiles','{}'))
        profiles=QComboBox()
        profiles.addItem(tr('현재 설정','Current selection'),'')
        for key in stored:
            profiles.addItem(key,key)
        d.form.addRow(tr('등록 목록','Profiles'),profiles)
        title=QLineEdit()
        d.form.addRow(tr('이름 / 버전','Name / release'),title)
        paths={}
        for k,name,pattern in [('db','FASTA / DB','*.fa *.faa *.fasta *.gz *.dmnd *.pin *.pal'),('meta','DAT / TSV','*.dat *.tsv *.gz'),
                               ('pfam','Pfam-A','*.hmm *.gz'),('obo','GO OBO','*.obo *.gz'),('pfam2go','Pfam2GO','*')]:
            paths[k]=d.path(name,pattern,m.files[k].text() if k in m.files else m.go_paths.get(k,''))
        current={k:w.text() for k,w in paths.items()}
        info=note('')
        def size():
            files=[Path(w.text()) for w in paths.values() if w.text()]
            info.setText(tr('파일 합계','Total size')+f'   {sum(p.stat().st_size for p in files if p.is_file())/2**20:,.1f} MiB')
        for w in paths.values():
            w.textChanged.connect(size)
        def select():
            name=profiles.currentData()
            title.setText(name)
            for k,w in paths.items():
                w.setText(stored.get(name,current).get(k,''))
        profiles.currentIndexChanged.connect(select)
        def forget():
            name=profiles.currentData()
            if name:
                stored.pop(name)
                profiles.removeItem(profiles.currentIndex())
                profiles.setCurrentIndex(0)
        d.box.addLayout(row(info,None,button(tr('목록에서 제거','Forget profile'),forget)))
        size()
        if d.finish(tr('등록 및 적용','Save and apply')):
            values={k:w.text().strip() for k,w in paths.items()}
            for v in values.values():
                if v and not Path(v).is_file():
                    QMessageBox.warning(d,'AnnoStudio',tr('파일을 찾을 수 없습니다. ','Missing file: ')+v)
                    return
            if name:=title.text().strip():
                stored[name]=values
            self.active=None
            self.prefs.setValue('db_profiles',json.dumps(stored))
            for key in ('db','meta','pfam'):
                m.files[key].setText(values[key])
            m.go_paths.update({k:values[k] for k in ('obo','pfam2go')})
            return True
        return False

    def publish(self):
        from .publish_ui import Publication
        Publication(self.m).exec()

    def fasta(self):
        m=self.m
        src=m.files['fasta'].text().strip()
        if not src:
            src=QFileDialog.getOpenFileName(m,'Protein FASTA')[0]
        if not src:return
        limit,ok=QInputDialog.getInt(m,'FASTA',tr('파일당 단백질 수 (0 = 한 파일) · 말단 * 제거',
                                                'Proteins per file (0 = one file) · remove terminal *'),0,0,100000000)
        if not ok:return
        parent=QFileDialog.getExistingDirectory(m,'FASTA')
        if parent:
            m.progress('export')
            m.launch(lambda w:search_io.export_fasta(src,parent,limit,w.cancel.is_set),'pack_faa')

    def save_project(self):
        m=self.m
        path=QFileDialog.getSaveFileName(m,'AnnoStudio','','AnnoStudio (*.annostudio)')[0]
        if not path:return
        if not path.lower().endswith('.annostudio'):path+='.annostudio'
        view=dict(text=m.find.text(),mode=m.mode.currentIndex(),selected=m.current().query if m.current() else '')
        m.progress('export')
        m.launch(lambda w:projects.save(path,m.model.rows,m.report,m.go.results,m.go.original,view,w.cancel.is_set),'project_save')

    def open_project(self):
        m=self.m
        path=QFileDialog.getOpenFileName(m,'AnnoStudio','','AnnoStudio (*.annostudio)')[0]
        if path and m.confirm():
            m.progress('check')
            m.launch(lambda w:projects.load(path,w.cancel.is_set),'project_load')

    def restore(self,result):
        m=self.m
        rows,report,m.go.results,m.go.original,view,self.temp=result
        cfg=report['config']
        self.reset()
        for k,w in m.files.items():
            w.setText(cfg.get(k,'') if k in ('fasta','gff') else '')
        m.go.update()
        m.mode.setCurrentIndex(view.get('mode',0))
        m.find.setText(view.get('text',''))
        for i,r in enumerate(rows):
            if r.query==view.get('selected'):
                m.table.selectRow(m.proxy.mapFromSource(m.model.index(i,0)).row())
                break
        m.dirty=False
        caption(m.status,('프로젝트 복원 완료  ·  재검색하려면 로컬 DB를 지정하세요.',
                          'Project restored  ·  Choose local databases to rerun a search.'))
