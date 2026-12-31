"""The local library is usable offline. Only two explicit actions can open a connection."""
from pathlib import Path
import json
import shutil
import sys
import threading
import time
from PySide6.QtCore import QThread, Signal, Qt, QUrl, QStandardPaths
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QDialog,QWidget,QFrame,QVBoxLayout,QHBoxLayout,QGridLayout,QLabel,
    QComboBox,QCheckBox,QLineEdit,QProgressBar,QFileDialog,QMessageBox,QPushButton)
from . import library as lib
from .ui import tr,button,label,row
from .go_ui import note


def human(n):
    return f'{n/2**30:.2f} GiB' if n>=2**30 else f'{n/2**20:.1f} MiB' if n>=2**20 else f'{n/1024:.0f} KiB'


def suggested_folder():
    # A prepared library next to a portable install is offered, never silently applied.
    if hasattr(sys,'annostudio_portable'):
        base=sys.annostudio_portable
    elif getattr(sys,'frozen',False):
        binary=Path(sys.executable).resolve()
        base=binary.parents[3] if sys.platform=='darwin' else binary.parent
    else:
        base=Path(__file__).resolve().parents[1]
    candidates=[base/'local-db']
    if base.parent.name=='dist':
        candidates.append(base.parent.parent/'local-db')
    for folder in candidates:
        if lib.saved(folder):
            return str(folder)
    return str(Path(QStandardPaths.writableLocation(QStandardPaths.AppLocalDataLocation))/'Databases')


def apply_set(workspace,root,record):
    m=workspace.m
    paths=lib.paths(root,record)
    for k,name in paths.items():
        if not lib.same_size(Path(name),lib.asset(record,k)):
            raise ValueError(tr('파일이 없거나 크기가 다릅니다. 다시 설치하세요.','Missing or damaged file. Reinstall this set.')+' '+lib.NAMES[k])
    m.demo_policy=None
    for k in ('db','meta','pfam'):
        m.files[k].setText(paths.get(k,''))
    full=set(paths)==set(lib.NAMES)
    m.set_policy('d' if full else '',{})
    m.go_paths={k:paths[k] for k in ('obo','pfam2go') if k in paths}
    workspace.active=(root,record)
    if hasattr(m,'status'):
        from .ui import caption
        caption(m.status,('DB 적용  ·  '+lib.title(record),'DB applied  ·  '+lib.title(record)))
        m.status.setToolTip(tr('이미 열려 있는 결과는 변경되지 않습니다.','Existing results are unchanged.'))


def restore_default(workspace):
    prefs=workspace.prefs
    try:
        entry=json.loads(prefs.value('reference_default','{}'))
        if entry:
            root=Path(entry['root'])
            record=next(r for r in lib.saved(root) if r['id']==entry['id'])
            apply_set(workspace,root,record)
    except (ValueError,KeyError,TypeError,StopIteration,OSError):
        from .ui import caption
        caption(workspace.m.status,('기본 DB 경로를 확인하세요. DB 관리에서 다른 세트를 선택할 수 있습니다.',
                                    'Default database unavailable. Choose another set in Databases.'))


class Task(QThread):
    progress=Signal(str,str,object,object)

    def __init__(self,action):
        super().__init__()
        self.action=action
        self.cancel=threading.Event()
        self.result=None
        self.error=''
        self.last=0

    def tick(self,stage,key,done,total):
        now=time.monotonic()
        if done==total or now-self.last>.12:
            self.progress.emit(stage,key,done,total)
            self.last=now

    def run(self):
        try:
            self.result=self.action(self.tick,self.cancel.is_set)
        except InterruptedError:
            self.cancel.set()
        except Exception as e:
            self.error=str(e) or type(e).__name__


class Library(QDialog):
    def __init__(self,ws):
        super().__init__(ws.m)
        self.ws=ws
        self.prefs=ws.prefs
        self.job=None
        self.refs={}
        self.checked={}
        self.failed=set()
        self.setWindowTitle(tr('데이터베이스 관리','Database manager'))
        self.setMinimumWidth(820)
        self.resize(904,654)
        outer=QVBoxLayout(self)
        outer.setContentsMargins(23,19,23,19)
        outer.setSpacing(12)
        self.controls=QWidget()
        outer.addWidget(self.controls)
        box=QVBoxLayout(self.controls)
        box.setSpacing(12)
        box.setContentsMargins(0,0,0,0)
        self.manual=button(tr('직접 등록한 DB…','Custom files…'),self.custom)
        box.addLayout(row(label(tr('데이터베이스 관리','Database manager'),'title'),None,self.manual))
        self.root=QLineEdit()
        default=suggested_folder()
        self.root.setText(self.prefs.value('reference_folder',default))
        self.root.setReadOnly(True)
        self.root.setToolTip(self.root.text())
        self.root.setCursorPosition(len(self.root.text()))
        self.folder=button(tr('폴더 변경','Choose folder'),self.browse)
        self.reveal=button(tr('열기','Show'),self.show_folder)
        box.addLayout(row(label(tr('저장 위치','Location')),self.root,self.folder,self.reveal))
        self.sets=QComboBox()
        self.sets.setMinimumContentsLength(26)
        self.sets.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.verify=button(tr('무결성 검사','Verify files'),self.validate)
        self.apply=button(tr('적용','Apply'),self.activate,'main')
        selection=row(label(tr('설치 세트','Installed set')),self.sets,self.verify,self.apply)
        selection.setStretch(1,1)
        box.addLayout(selection)
        self.remember=QCheckBox(tr('적용할 때 다음 실행의 기본 DB로 저장','Remember applied set at startup'))
        self.remember.setChecked(True)
        self.clear_default=button(tr('기본값 해제','Clear default'),self.forget)
        box.addLayout(row(self.remember,None,self.clear_default))
        block=QFrame()
        block.setObjectName('panel')
        grid=QGridLayout(block)
        grid.setHorizontalSpacing(15)
        grid.setVerticalSpacing(8)
        grid.setContentsMargins(16,14,16,14)
        for i,title in enumerate([tr('공식 자료','Reference'),tr('설치 버전','Installed'),tr('서버 버전','Available'),
                                  tr('용량','Size'),tr('상태','Status')]):
            grid.addWidget(label(title,'small'),0,i)
        self.ticks={}
        self.cells={}
        for i,key in enumerate(lib.NAMES,1):
            cb=QCheckBox(lib.LABELS[key])
            cb.setChecked(True)
            cb.setToolTip(lib.NAMES[key])
            self.ticks[key]=cb
            grid.addWidget(cb,i,0)
            self.cells[key]=[label('—') for _ in range(4)]
            for j,cell in enumerate(self.cells[key],1):
                grid.addWidget(cell,i,j)
            cb.toggled.connect(lambda value,k=key:self.toggle(k,value))
        grid.setColumnStretch(0,3)
        grid.setColumnStretch(4,2)
        box.addWidget(block)
        self.retain=QCheckBox(tr('업데이트할 때 현재 세트의 선택하지 않은 자료 유지',
                               'Carry over unselected files from the installed set'))
        self.retain.setChecked(True)
        box.addWidget(self.retain)
        self.usage=note('')
        box.addWidget(self.usage)
        desc=note(tr('전체 5개를 적용하면 D 방식, 일부만 적용하면 최상위 1개를 사용합니다. Swiss-Prot 두 파일은 한 쌍입니다. 버전 확인과 설치 때만 공식 서버에 연결합니다.',
                     'A full set selects D. A partial set selects Top hit. Swiss-Prot files are paired. Only Check and Install connect to official servers.'))
        box.addWidget(desc)
        outer.addStretch()
        self.bar=QProgressBar()
        self.bar.setFixedHeight(7)
        self.bar.setTextVisible(False)
        self.status=note('')
        self.status.setMinimumHeight(42)
        self.status.setTextInteractionFlags(Qt.TextSelectableByMouse)
        outer.addWidget(self.bar)
        outer.addWidget(self.status)
        self.check=button(tr('버전 확인','Check versions'),self.lookup)
        self.start=button(tr('선택 설치 / 업데이트','Install / update'),self.download,'main')
        self.close_btn=button(tr('닫기','Close'),self.reject)
        self.stop=button(tr('취소','Cancel'),self.interrupt)
        self.stop.hide()
        outer.addLayout(row(self.close_btn,self.stop,None,self.check,self.start))
        self.sets.currentIndexChanged.connect(self.refresh)
        self.retain.toggled.connect(self.refresh)
        self.scan(ws.active[1]['id'] if ws.active else '')
        if self.sets.currentData():
            self.status.setText(tr('설치된 세트를 찾았습니다. 적용을 누르면 오프라인에서 사용할 수 있습니다.',
                                   'Installed set found. Click Apply to use it offline.'))
        else:
            self.status.setText(tr('기존 DB가 있다면 해당 폴더를 저장 위치로 지정하세요. 선택 설치가 끝나면 적용을 누르세요.',
                                   'Choose a folder containing existing files to reuse them. Click Apply after installation.'))

    def directory(self):
        return Path(self.root.text()).expanduser()

    def browse(self):
        p=QFileDialog.getExistingDirectory(self,tr('DB 저장 위치','Database location'),str(self.directory()))
        if p:
            self.root.setText(p)
            self.root.setToolTip(p)
            self.prefs.setValue('reference_folder',p)
            self.scan()
            self.status.setText(tr('저장 위치를 변경했습니다. 기존 파일은 이동하지 않습니다.',
                                   'Location changed. Existing files stay where they are.'))

    def show_folder(self):
        p=self.directory()
        if (p/'AnnoStudio-library').is_dir():
            p=p/'AnnoStudio-library'
        if p.exists():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(p)))

    def scan(self,chosen=''):
        records=lib.saved(self.directory())
        self.sets.blockSignals(True)
        self.sets.clear()
        self.sets.addItem(tr('새 세트 설치','New installation'),None)
        for record in records:
            self.sets.addItem(lib.title(record),record)
        self.sets.setCurrentIndex(next((i for i in range(1,self.sets.count()) if self.sets.itemData(i)['id']==chosen),
                                       1 if records else 0))
        self.sets.blockSignals(False)
        self.refresh()

    def toggle(self,key,value):
        if key in ('db','meta'):
            other=self.ticks['meta' if key=='db' else 'db']
            other.blockSignals(True)
            other.setChecked(value)
            other.blockSignals(False)
        self.refresh()

    def selected(self):
        return [k for k,cb in self.ticks.items() if cb.isChecked()]

    def refresh(self,*args):
        record=self.sets.currentData()
        base=self.directory()
        self.sets.setToolTip(self.sets.currentText())
        if not self.job and self.sender() is self.sets:
            self.status.clear()
        self.reveal.setEnabled(base.is_dir())
        self.clear_default.setEnabled(bool(self.prefs.value('reference_default','')))
        self.retain.setEnabled(bool(record))
        self.verify.setEnabled(bool(record))
        self.apply.setEnabled(bool(record) and (base,record['id']) not in self.failed)
        needed=0
        size=0
        selected=self.selected()
        exact=all(k in self.refs for k in selected)
        for k,fields in self.cells.items():
            current=lib.asset(record,k) if record and k in record['assets'] else None
            a=self.refs.get(k)
            actual=a or current
            n=actual.size if actual else lib.SIZES[k]
            cached=bool(actual and lib.same_size(lib.location(base,actual),actual))
            part=lib.partial(base,actual) if actual else None
            done=part.stat().st_size if part and part.is_file() else 0
            if k in selected:
                size+=n
                if not cached:
                    needed+=max(0,n-done)
            if current and not lib.same_size(lib.location(base,current),current):
                status=tr('파일 확인 필요','Check files')
                self.apply.setEnabled(False)
            elif done and not cached:
                status=tr('이어받기','Resume')
            elif a and current and a.token!=current.token:
                status=tr('업데이트 있음','Update available')
            elif cached:
                status=tr('최신','Current') if a and current else tr('설치됨','Installed')
            elif (base/lib.NAMES[k]).is_file():
                status=tr('로컬 후보','Local copy')
            else:
                status=tr('설치 가능','Available') if a else '—'
            for cell,value in zip(fields,[current.release if current else '—',a.release if a else '—',human(n),status]):
                cell.setText(value)
            fields[-1].setToolTip(str(lib.location(base,current)) if current else lib.NAMES[k])
        self.check.setEnabled(bool(selected))
        self.start.setEnabled(bool(selected))
        self.start.setText(tr('선택 설치 / 업데이트','Install / update') if not any(self.ticks[k].isChecked() and self.cells[k][-1].text()==tr('이어받기','Resume') for k in lib.NAMES)
                           else tr('이어서 설치','Resume install'))
        try:
            parent=next(p for p in (base,*base.parents) if p.exists())
            free=human(shutil.disk_usage(parent).free)
        except (StopIteration,OSError):
            free='—'
        self.usage.setText(tr(f'선택 {len(selected)}개  ·  {human(size)}    /    최대 전송 {human(needed)}    /    여유 {free}',
                              f'{len(selected)} selected  ·  {human(size)}    /    Up to {human(needed)} to transfer    /    Free {free}')+
                           ('' if exact else tr('  (예상)','  (estimate)')))

    def forget(self):
        self.prefs.remove('reference_default')
        self.refresh()
        self.status.setText(tr('시작 시 자동 적용을 해제했습니다. 파일은 유지됩니다.',
                               'Startup default cleared. Files are unchanged.'))

    def activate(self):
        record=self.sets.currentData()
        if not record:return
        root=self.directory()
        try:
            apply_set(self.ws,root,record)
        except Exception as e:
            QMessageBox.warning(self,'AnnoStudio',str(e))
            return
        self.prefs.setValue('reference_folder',str(root))
        if self.remember.isChecked():
            self.prefs.setValue('reference_default',json.dumps(dict(root=str(root),id=record['id'])))
        self.accept()

    def custom(self):
        if self.ws.custom_databases():
            self.accept()

    def validate(self):
        root=self.directory()
        record=self.sets.currentData()
        self.run('verify',lambda tick,cancel:lib.verify(root,record,tick,cancel))

    def lookup(self):
        keys=self.selected()
        self.run('check',lambda tick,cancel:lib.catalog(keys,tick,cancel))

    def download(self):
        keys=self.selected()
        root=self.directory()
        keep=self.sets.currentData() if self.retain.isChecked() else None
        cfg=self.ws.m.config()
        source={k:getattr(cfg,k,'') for k in lib.NAMES}
        known={k:self.refs[k] for k in keys if k in self.refs and time.monotonic()-self.checked.get(k,0)<600}
        def install(tick,cancel):
            refs=known if len(known)==len(keys) else lib.catalog(keys,tick,cancel)
            return refs,lib.install(root,refs,tick,cancel,source=source,retain=keep)
        self.run('download',install)

    def run(self,kind,action):
        if self.job:return
        self.kind=kind
        self.controls.setEnabled(False)
        for btn in (self.close_btn,self.check,self.start):btn.setEnabled(False)
        self.stop.setEnabled(True)
        self.stop.show()
        self.bar.setRange(0,0)
        self.status.setText(tr('처리 중…','Working…'))
        self.job=Task(action)
        self.job.progress.connect(self.progress)
        self.job.finished.connect(self.task_done)
        self.job.start()

    def progress(self,stage,key,n,total):
        if not self.job or self.job.cancel.is_set():return
        labels={'check':('배포 정보 조회','Checking release'),'verify':('무결성 검사','Verifying'),
                'copy':('로컬 복사','Copying locally'),'download':('다운로드','Downloading')}
        size=''
        if total:
            self.bar.setRange(0,1000)
            self.bar.setValue(int(1000*n/total))
            size=f'   ·   {human(n)} / {human(total)}  ({100*n/total:.1f}%)'
        self.status.setText(tr(*labels[stage])+'   ·   '+lib.LABELS[key]+size)

    def task_done(self):
        job,self.job=self.job,None
        job.deleteLater()
        self.stop.hide()
        self.close_btn.setEnabled(True)
        self.controls.setEnabled(True)
        self.bar.setRange(0,1000)
        self.bar.setValue(0)
        if job.error:
            if self.kind=='verify':
                self.failed.add((self.directory(),self.sets.currentData()['id']))
            self.checked.clear()
            self.status.setText(tr('처리 실패  ·  ','Failed  ·  ')+job.error[:360])
        elif job.result is None:
            self.status.setText(tr('취소했습니다. 다시 설치하면 가능한 파일은 이어받습니다.',
                                   'Cancelled. Install again to resume supported files.'))
        else:
            self.bar.setValue(1000)
            if self.kind=='check':
                self.refs.update(job.result)
                self.checked.update({k:time.monotonic() for k in job.result})
                self.status.setText(tr('선택한 자료의 버전을 확인했습니다. 기존 DB는 그대로입니다.',
                                       'Checked selected versions. Existing files are unchanged.'))
            elif self.kind=='verify':
                self.failed.discard((self.directory(),job.result['id']))
                self.status.setText(tr('세트의 모든 파일이 저장된 체크섬과 일치합니다.',
                                       'All files match the recorded checksums.'))
            else:
                refs,(record,downloaded,reused)=job.result
                self.refs.update(refs)
                self.failed.discard((self.directory(),record['id']))
                self.checked.update({k:time.monotonic() for k in refs})
                self.prefs.setValue('reference_folder',str(self.directory()))
                self.scan(record['id'])
                self.status.setText(tr(f'설치 완료  ·  다운로드 {downloaded}개, 재사용 {reused}개. 적용을 눌러 사용하세요.',
                                       f'Installed  ·  {downloaded} downloaded, {reused} reused. Click Apply to use.'))
        self.refresh()

    def interrupt(self):
        if self.job:
            self.job.cancel.set()
            self.stop.setEnabled(False)
            self.status.setText(tr('현재 전송을 중단하는 중입니다…','Stopping the current transfer…'))

    def reject(self):
        if self.job:
            self.interrupt()
        else:
            super().reject()

    def closeEvent(self,event):
        if self.job:
            self.interrupt()
            event.ignore()
        else:
            super().closeEvent(event)
