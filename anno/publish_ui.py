"""Offline publication preview and export."""
from pathlib import Path
from PySide6.QtCore import Qt
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QFormLayout,QComboBox,QLabel,QCheckBox,QSpinBox,
                                 QFileDialog,QMessageBox,QFontComboBox,QLineEdit,QWidget)
from . import figures,projects,ui
from .ui import button,tr,row,label


class Publication(QDialog):
    def __init__(self,m):
        super().__init__(m)
        self.main=m
        self.setWindowTitle(tr('Figure 및 Table 내보내기','Figures and tables'))
        self.resize(1080,665)
        outer=QVBoxLayout(self)
        outer.setContentsMargins(24,20,24,20)
        outer.addWidget(label(tr('Figure 및 Table','Figures and tables'),'title'))
        layout=QHBoxLayout()
        outer.addLayout(layout,1)
        layout.setSpacing(20)
        panel=QWidget()
        panel.setFixedWidth(325)
        layout.addWidget(panel)
        form=QFormLayout(panel)
        form.setContentsMargins(0,8,0,0)
        form.setSpacing(10)
        def combo(title,items):
            field=QComboBox()
            for text,value in items:
                field.addItem(text,value)
            form.addRow(title,field)
            return field
        records=m.model.rows
        choices=[(tr('주석 현황','Annotation summary'),'summary'),(tr('서열 일치율','Sequence identity'),'identity'),('E-value','evalue'),(tr('전체 단백질 주석 표','All annotations (table)'),'annotations')]
        if 'interpro' in m.go.results:
            choices.append((tr('GO 출처 비교','GO sources'),'overlap'))
        if any(r.policy in ('c','d') for r in records):
            choices.append((tr('GO 근거 검토','GO review'),'review'))
        for key,title in [('slim','GO Slim'),('enrichment','GO enrichment')]:
            if key in m.go.results:
                choices.append((title,key))
        self.kind=combo(tr('자료','Data'),choices)
        self.lang=combo(tr('그림 언어','Language'),[('English',False),('한국어',True)])
        self.lang.setCurrentIndex(int(ui.KO))
        self.title=QLineEdit()
        self.title.setPlaceholderText(tr('자동 제목','Automatic title'))
        form.addRow(tr('제목','Title'),self.title)
        self.aspect=combo('GO',[(tr('전체','All'),''),('BP','BP'),('MF','MF'),('CC','CC')])
        self.top=QSpinBox()
        self.top.setRange(1,30)
        self.top.setValue(10)
        form.addRow(tr('그림 표시 수','Top terms'),self.top)
        self.only=QCheckBox(tr('FDR 통과 항목만','Significant terms only'))
        self.only.setChecked(True)
        form.addRow('',self.only)
        self.fonts=QFontComboBox()
        self.fonts.setMaximumWidth(200)
        from PySide6.QtGui import QFont,QFontDatabase
        families=set(QFontDatabase.families())
        for family in ('Arial','Helvetica Neue','DejaVu Sans','Malgun Gothic'):
            if family in families:
                self.fonts.setCurrentFont(QFont(family))
                break
        form.addRow(tr('글꼴','Font'),self.fonts)
        self.palette=combo(tr('색상','Palette'),[(tr('기본','Default'),0),(tr('색각 친화','Colorblind safe'),1),(tr('흑백','Grayscale'),2)])
        self.width_mm=QSpinBox()
        self.width_mm.setRange(75,250)
        self.width_mm.setValue(180)
        form.addRow(tr('폭 (mm)','Width (mm)'),self.width_mm)
        self.dpi=combo('DPI',[(str(n),n) for n in (300,600,1200)])
        self.clear=QCheckBox(tr('투명 배경','Transparent background'))
        form.addRow('',self.clear)
        self.preview=QLabel()
        self.preview.setAlignment(Qt.AlignCenter)
        self.preview.setMinimumSize(400,260)
        self.preview.setStyleSheet('background:white; border:1px solid #dae4e9;')
        from PySide6.QtWidgets import QSizePolicy
        self.preview.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Ignored)
        layout.addWidget(self.preview,1)
        self.info=label('','small')
        self.info.setWordWrap(True)
        outer.addWidget(self.info)
        self.picture=button(tr('그림 저장…','Save figure…'),lambda:self.write(True),'main')
        self.sheet=button(tr('표 저장…','Save table…'),lambda:self.write(False))
        outer.addLayout(row(button(tr('닫기','Close'),self.accept),None,self.sheet,self.picture))
        for c in (self.kind,self.aspect,self.lang,self.palette,self.fonts):
            c.currentIndexChanged.connect(self.update_plot)
        self.kind.currentIndexChanged.connect(lambda *a:self.title.clear())
        self.top.valueChanged.connect(self.update_plot)
        self.title.textChanged.connect(self.update_plot)
        self.only.toggled.connect(self.update_plot)
        self.update_plot()

    def resizeEvent(self,event):
        super().resizeEvent(event)
        self.scale()

    def scale(self):
        if getattr(self,'pix',None):
            self.preview.setPixmap(self.pix.scaled(self.preview.size(),Qt.KeepAspectRatio,Qt.SmoothTransformation))

    def update_plot(self,*args):
        key=self.kind.currentData()
        self.aspect.setEnabled(key in ('slim','enrichment'))
        self.top.setEnabled(self.aspect.isEnabled())
        self.only.setEnabled(key=='enrichment')
        f=self.fig=figures.data(self.main.model.rows,self.main.go.results,key,self.top.value(),self.aspect.currentData(),
                                self.lang.currentData(),self.only.isChecked())
        f.title=self.title.text().strip() or f.title
        self.picture.setEnabled(bool(f.points))
        self.sheet.setEnabled(bool(f.rows))
        self.info.setText(tr(f'그림 {len(f.points):,}항목  ·  표 {len(f.rows):,}행   |   전체 분석 기준입니다. GO Slim과 enrichment는 실행 후 선택할 수 있습니다.',
                             f'{len(f.points):,} plotted · {len(f.rows):,} table rows   |   All records. Run GO Slim or enrichment to enable their figures.'))
        self.pix=None
        if key=='annotations':
            self.preview.setText(tr(f'단백질 {len(f.rows):,}개  ·  전체 주석 표\n\nID, 기능명, GO, Pfam, InterPro, 채택 상태 등 {len(f.headers)}개 열',
                                    f'{len(f.rows):,} proteins  ·  Full table\n\n{len(f.headers)} columns including IDs, product, GO, Pfam and InterPro'))
            return
        if not f.points:
            self.preview.setText(tr('해당 자료가 없습니다. 필터를 확인하세요.','No data. Check the filters.'))
            return
        self.pix=QPixmap.fromImage(figures.render(f,font=self.fonts.currentFont().family(),palette=self.palette.currentData()))
        self.scale()

    def write(self,picture):
        formats=['SVG','PDF','PNG','TIFF'] if picture else ['XLSX','TSV','CSV']
        filters=';;'.join(f'{x} (*.{x.lower()})' for x in formats)
        filename,choice=QFileDialog.getSaveFileName(self,self.windowTitle(),self.fig.key,filters)
        if not filename:
            return
        if Path(filename).suffix[1:].upper() not in formats:
            filename+='.'+choice.split()[0].lower()
        try:
            if picture:
                projects.atomic(filename,lambda path:figures.render(self.fig,path,self.width_mm.value(),
                    self.dpi.currentData(),self.fonts.currentFont().family(),self.palette.currentData(),self.clear.isChecked()))
            else:
                projects.atomic(filename,lambda path:figures.table(path,self.fig))
            if not picture and filename.lower().endswith('.xlsx') and figures.separate_members(self.fig) is not None:
                self.info.setText(tr('저장 완료  ·  ID 목록은 Members 시트에 있습니다.  ','Saved  ·  ID lists are in the Members sheet.  ')+filename)
            else:
                self.info.setText(tr('저장 완료   ·   ','Saved   ·   ')+filename)
        except Exception as exc:
            QMessageBox.warning(self,'AnnoStudio',str(exc))
