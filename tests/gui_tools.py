"""Drive 0.6.0 dialogs on Qt's offscreen test platform."""
import time
from pathlib import Path
from PySide6.QtCore import QTimer, Qt
from PySide6.QtWidgets import QApplication,QMessageBox,QPlainTextEdit,QComboBox
from anno.go_ui import View, Form
from anno.ui import FileEdit
from anno import engine

def exercise(w,out):
    app=QApplication.instance()
    base=engine.ROOT/'examples'
    out=Path(out)
    errors=[]
    warning=QMessageBox.warning
    question=QMessageBox.question
    QMessageBox.warning=lambda *a:errors.append(str(a[-1]))
    QMessageBox.question=lambda *a:QMessageBox.Yes
    def capture(dlg,name):
        dlg.grab().save(str(out/(name+'.png')))
    def wait_job():
        until=time.monotonic()+40
        while w.job and time.monotonic()<until:
            app.processEvents()
            time.sleep(.01)
        app.processEvents()
        assert not w.job and not errors,errors
    def form(callback,action):
        def see():
            dlg=app.activeModalWidget()
            try:
                assert isinstance(dlg,Form)
                callback(dlg)
                dlg.accept()
            except Exception as e:
                errors.append(repr(e))
                if dlg:dlg.reject()
        QTimer.singleShot(0,see)
        action.click()
    def view(name,accept=True):
        def see():
            dlg=app.activeModalWidget()
            if not isinstance(dlg,View):
                if w.job and not errors:
                    QTimer.singleShot(30,see)
                else:
                    errors.append('Result did not open')
                return
            try:
                assert dlg.proxy.rowCount()>0
                capture(dlg,name)
                dlg.table.sortByColumn(0,Qt.AscendingOrder)
                if accept:dlg.accept()
                else:dlg.reject()
            except Exception as e:
                errors.append(repr(e));dlg.reject()
        QTimer.singleShot(15,see)
        wait_job()
    def load(dlg):
        f=dlg.findChildren(FileEdit)
        f[0].setText(str(base/'proteins.faa'))
        f[2].setText(str(base/'genes.gff3'))
        capture(dlg,'load')
    form(load,w.go.open)
    wait_job()
    assert len(w.model.rows)==4
    def ipr(dlg):
        dlg.findChild(FileEdit).setText(str(base/'synthetic.interpro.xml'))
        capture(dlg,'ipr_config')
    form(ipr,w.go.ipr)
    view('preview_cancel',False)
    assert not w.go.results and not w.model.rows[0].go
    form(ipr,w.go.ipr)
    view('preview')
    assert w.model.rows[0].go==['GO:0005737']
    form(lambda d:capture(d,'slim_config'),w.go.slim)
    view('slim')
    w.lang_button.click()
    def enrich(d):
        d.findChildren(QPlainTextEdit)[0].setPlainText('PROT_A\nPROT_C')
        capture(d,'fisher_config')
    form(enrich,w.go.enrich)
    view('enrichment')
    capture(w,'tools')
    assert set(w.go.results)=={'slim','enrichment','interpro'}
    w.bulk(True)
    path,n=engine.export(out,w.model.rows,w.report,w.go.results)
    assert n==3 and (path/'slim.annot').is_file()
    from tests.gui_v7 import exercise as v7
    v7(w,out)
    w.dirty=False
    # Reopen the saved review to exercise undo after restoring a project.
    from anno import projects
    w.launch(lambda worker:projects.load(out/'Portable.annostudio'),'project_load')
    wait_job()
    w.go.undo.click()
    assert not w.go.results and not w.model.rows[0].go and not w.model.rows[0].accepted
    assert w.go.ipr.isEnabled()
    QMessageBox.question=question
    QMessageBox.warning=warning
    print('0.6 GUI OK') if __import__('sys').stdout else None
