"""Run the same UI path against the native search binary in an offscreen window."""
import os
import tempfile
import time
from pathlib import Path
from PySide6.QtCore import Qt, QSettings, QTimer
from PySide6.QtWidgets import QMessageBox, QComboBox, QTableWidget
from anno.ui import Main,create

def smoke(out):
    import pyhmmer
    from anno.engine import export
    assert pyhmmer.__version__
    settings=QSettings(str(Path(out)/'test-locale.ini'),QSettings.IniFormat)
    settings.setValue('lang','ko')
    app=create(settings)
    w=Main()
    w.cache=Path(out)/'cache'
    errors=[]
    QMessageBox.warning=lambda *a:errors.append(str(a[-1]))
    w.show()
    w.grab().save(str(Path(out)/'default-d.png'))
    assert w.config().policy=='d' and 'D ' in w.go_options.text()
    w.lang_button.click()
    assert w.config().policy=='d' and 'D ' in w.go_options.text()
    assert w.start.text()=='Run analysis' and w.lang_button.text()=='한국어'
    def choose():
        dlg=app.activeModalWidget()
        dlg.findChild(QComboBox).setCurrentIndex(2)
        dlg.accept()
    QTimer.singleShot(0,choose)
    w.go_options.click()
    assert w.config().policy=='b' and 'Pfam' in w.go_options.text()
    def choose_c():
        dlg=app.activeModalWidget()
        dlg.findChild(QComboBox).setCurrentIndex(3)
        from PySide6.QtWidgets import QLineEdit
        tax=next(x for x in dlg.findChildren(QLineEdit) if x.placeholderText())
        tax.setText('3702')
        dlg.grab().save(str(Path(out)/'settings-c.png'))
        dlg.accept()
    QTimer.singleShot(0,choose_c)
    w.go_options.click()
    assert w.config().policy=='c' and w.config().taxid=='3702'
    def choose_d():
        dlg=app.activeModalWidget()
        dlg.findChild(QComboBox).setCurrentIndex(4)
        dlg.grab().save(str(Path(out)/'settings-d.png'))
        dlg.accept()
    QTimer.singleShot(0,choose_d)
    w.go_options.click()
    assert w.config().policy=='d' and not w.config().taxid
    assert w.summary.text().startswith('Offline') and w.status.text().startswith('Ready')
    assert settings.value('lang')=='en'
    w.demo()
    cfg=w.config()
    assert not cfg.policy
    w.lang_button.click()
    assert w.config()==cfg and w.status.text().startswith('합성 예제')
    app.processEvents()
    w.grab().save(str(Path(out)/'start.png'))
    w.start.click()
    worker=w.job
    assert worker and w.lang_button.isEnabled() and not w.inputs.isEnabled()
    w.lang_button.click()
    assert w.job is worker and w.stop.text()=='Cancel'
    assert w.status.text().startswith('Checking input files')
    until=time.monotonic()+30
    while w.job and time.monotonic()<until:
        app.processEvents()
        time.sleep(.01)
    assert not errors and not w.job,errors
    assert w.proxy.rowCount()==4
    assert w.status.text().startswith('Complete')
    assert w.proxy.index(2,3).data()=='Unknown'
    w.lang_button.click()
    assert not w.dirty and w.proxy.index(2,3).data()=='미동정'
    assert w.model.headerData(0,Qt.Horizontal,Qt.DisplayRole)=='채택'
    assert w.proxy.setData(w.proxy.index(0,0),Qt.Checked.value,Qt.CheckStateRole)
    assert w.model.rows[0].accepted
    assert w.dirty
    w.mode.setCurrentIndex(1)
    w.bulk(True)
    w.mode.setCurrentIndex(0)
    app.processEvents()
    assert sum(r.accepted for r in w.model.rows)==2
    assert w.save.isEnabled()
    w.find.setText('PROT_B')
    w.mode.setCurrentIndex(4)
    w.table.selectRow(0)
    selected=w.current()
    assert selected.query=='PROT_B'
    w.lang_button.click()
    app.processEvents()
    assert w.current() is selected and w.dirty and selected.accepted
    assert w.mode.currentText()=='Accepted' and w.find.text()=='PROT_B'
    assert w.proxy.rowCount()==1 and w.proxy.index(0,2).data()=='Linked'
    assert w.model.headerData(0,Qt.Horizontal,Qt.DisplayRole)=='Keep'
    assert '2 accepted' in w.summary.text() and '2 eligible' in w.note.text()
    assert w.find.placeholderText().startswith('Search') and w.config()==cfg
    w.grab().save(str(Path(out)/'english.png'))
    original=selected.product
    selected.product='사용자 편집 · Test'
    selected.edited=True
    w.notify()
    w.lang_button.click()
    assert w.mode.currentText()=='채택됨' and w.current() is selected
    assert w.proxy.index(0,3).data()=='사용자 편집 · Test' and selected.edited
    selected.product=original
    selected.edited=False
    w.notify()
    assert settings.value('lang')=='ko'
    w.find.clear()
    w.mode.setCurrentIndex(0)
    w.table.selectRow(0)
    dest, n = export(out, w.model.rows, w.report)
    assert n == 2 and (dest/'annotated.gff3').is_file()
    w.grab().save(str(Path(out)/'review.png'))
    from anno.go_score import Evidence
    w.current().scores=[Evidence('GO:0000001','DEMO_01','IDA',60,0,1,1,'',60,60,True,True)]
    w.describe()
    observed=[]
    def inspect():
        dlg=app.activeModalWidget()
        table=dlg.findChild(QTableWidget)
        observed.append((table.item(0,0).text(),table.item(0,1).text()))
        dlg.accept()
    QTimer.singleShot(0,inspect)
    w.show_scores()
    assert observed==[('GO:0000001','✓ 60.00')]
    from anno.representative import Candidate,Support
    r=w.current()
    r.policy='c'
    r.ranking=[Candidate('DEMO_01',1,260,1e-65,96,97,'3702','Brassicaceae',.91,True,'Example',True,98.95,True)]
    r.scores=[Support('GO:0000001','DEMO_01','IDA',3,4,'Pfam:PF99999','shared','corroborated','')]
    w.describe()
    def inspect_c():
        dlg=app.activeModalWidget()
        choices,support=dlg.findChildren(QTableWidget)
        observed.append((choices.item(0,0).text(),support.item(0,3).text()))
        dlg.grab().save(str(Path(out)/'review-c.png'))
        dlg.accept()
    QTimer.singleShot(0,inspect_c)
    w.show_scores()
    assert observed[-1]==('✓ DEMO_01','3/4')
    w.report['config']['policy']='c'
    w.translate_filters()
    r.scores[0].level='review'
    w.mode.setCurrentIndex(5)
    assert w.proxy.rowCount()==1
    w.lang_button.click()
    assert w.mode.currentText()=='GO review flags'
    from anno.representative import ObservedHit,TopSupport
    r.policy=w.report['config']['policy']='d'
    r.ranking=[ObservedHit('DEMO_01',True,260,1e-65,96,97,'3702','Example',True,False)]
    r.scores=[TopSupport('GO:0000001','DEMO_01','IDA',3,4,'Pfam:PF99999','shared','review',
                         'short_alignment','MF',2,1,3,'Test',False,0.75,0.50),
              TopSupport('GO:0000002','DEMO_01','IEA',0,4,'Pfam:PF99998','shared','no_comparator',
                         '','CC',0,0,0,'InterPro',True)]
    w.lang_button.click()
    assert w.proxy.rowCount()==1 and w.mode.currentText()=='GO 검토 필요'
    w.table.selectRow(0)
    def inspect_d():
        dlg=app.activeModalWidget()
        support,terms=dlg.findChildren(QTableWidget)
        observed.append((support.item(0,1).text(),terms.item(0,8).text()))
        observed.append((terms.item(0,5).text(),terms.item(1,3).text(),terms.item(1,6).text(),terms.item(0,1).text()))
        dlg.grab().save(str(Path(out)/'review-d.png'))
        from PySide6.QtWidgets import QPushButton,QPlainTextEdit
        def inspect_methods():
            child=app.activeModalWidget()
            observed.append(child.findChild(QPlainTextEdit).toPlainText())
            child.accept()
        QTimer.singleShot(0,inspect_methods)
        next(x for x in dlg.findChildren(QPushButton) if '문헌' in x.text()).click()
        dlg.accept()
    QTimer.singleShot(0,inspect_d)
    w.show_scores()
    assert '10.1093/bioinformatics/btz595' in observed.pop()
    assert observed[-2:]==[('Top 1','부분 정렬'),('2/3','비교 자료 없음','Pfam:PF99998 *','0.750')]
    w.files['meta'].setText(str(Path(out)/'real.dat'))
    assert w.config().policy=='d'
    from tests.gui_tools import exercise
    w.dirty=False
    exercise(w,out)
    w.dirty=False
    w.close()
    # This smoke test never enters app.exec(), so drain deferred widget
    # deletions on the GUI thread before QApplication is torn down.
    from PySide6.QtCore import QEvent
    w.deleteLater()
    app.sendPostedEvents(None, QEvent.DeferredDelete)
    if __import__('sys').stdout:
        print('GUI smoke OK')

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as folder:
        smoke(os.environ.get('ANNO_TEST_DIR',folder))
