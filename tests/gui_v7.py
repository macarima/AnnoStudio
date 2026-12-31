"""Exercise new controls in the packaged build as well as from source."""
from pathlib import Path
import time
import zipfile
from xml.etree import ElementTree as ET
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication,QComboBox,QFileDialog,QMessageBox
from anno import engine,figures,search_io
from anno.publish_ui import Publication


def exercise(m,out):
    app=QApplication.instance()
    directory=Path(out)
    failures=[]
    old=QMessageBox.warning
    QMessageBox.warning=lambda *a:failures.append(str(a[-1]))
    def wait():
        limit=time.monotonic()+40
        while m.job and time.monotonic()<limit:
            app.processEvents()
            time.sleep(.01)
        app.processEvents()
        assert not m.job and not failures,failures
    def dialog(fn):
        def handle():
            d=app.activeModalWidget()
            try:
                fn(d)
                d.accept()
            except Exception as exc:
                failures.append(repr(exc))
                if d:d.reject()
        QTimer.singleShot(10,handle)
    def preview(d):
        assert isinstance(d,Publication)
        d.kind.setCurrentIndex(d.kind.findData('enrichment'))
        d.only.setChecked(False)
        assert d.fig.rows
        d.grab().save(str(directory/'preview070.png'))
        d.kind.setCurrentIndex(0)
        for ext in ['png','tiff','pdf','svg','xlsx','csv','tsv']:
            path=directory/('summary.'+ext)
            original=QFileDialog.getSaveFileName
            try:
                QFileDialog.getSaveFileName=lambda *a:(str(path),ext)
                d.write(ext not in ('csv','tsv','xlsx'))
            finally:
                QFileDialog.getSaveFileName=original
            assert path.stat().st_size>80
        ET.parse(directory/'summary.svg')
        with zipfile.ZipFile(directory/'summary.xlsx') as z:
            assert z.testzip() is None
    dialog(preview)
    m.workspace.plot.click()
    assert not failures,failures
    m.find.setText('PROT_A')
    project=directory/'Portable.annostudio'
    original=QFileDialog.getSaveFileName
    try:
        QFileDialog.getSaveFileName=lambda *a:(str(project),'')
        m.workspace.save.click()
        wait()
    finally:
        QFileDialog.getSaveFileName=original
    assert project.exists()
    m.find.clear()
    original=QFileDialog.getOpenFileName
    try:
        QFileDialog.getOpenFileName=lambda *a:(str(project),'')
        m.workspace.open_project()
        wait()
    finally:
        QFileDialog.getOpenFileName=original
    assert m.find.text()=='PROT_A' and m.model.rows[0].accepted
    assert set(m.go.results)=={'interpro','slim','enrichment'} and m.go.original
    m.find.clear()
    def options(d):
        c=d.findChild(QComboBox)
        c.setCurrentIndex(1)
        d.grab().save(str(directory/'blast.png'))
        c.setCurrentIndex(2)
        from anno.ui import FileEdit
        d.findChild(FileEdit).setText(str(directory/'hit.tsv'))
    (directory/'hit.tsv').write_text('PROT_A\tDEMO_01\t100\t110\t0\t0\t1\t110\t1\t110\t0\t210\n')
    m.demo()
    dialog(options)
    m.workspace.engine.click()
    assert m.config().source=='external' and not m.config().db
    m.start.click()
    wait()
    assert m.model.rows[0].hit=='DEMO_01'
    try:
        search_io.executable('blastp')
        search_io.executable('makeblastdb')
    except OSError:
        pass
    else:
        m.demo()
        dialog(lambda d:d.findChild(QComboBox).setCurrentIndex(1))
        m.workspace.engine.click()
        assert m.config().source=='blastp'
        m.start.click()
        wait()
        assert m.model.rows[0].method=='NCBI-BLAST+'
    dialog(lambda d:d.grab().save(str(directory/'db.png')))
    m.workspace.databases()
    # External imports deliberately omit the reference FASTA. Test all five in local mode.
    m.workspace.reset()
    exercise_library(m,directory)
    assert not failures,failures
    QMessageBox.warning=old
    if __import__('sys').stdout:
        print('0.7 GUI OK')


def exercise_library(m,directory):
    """Use tiny local fixtures in the same dialogs and threads as a real installation."""
    from anno import library as lib
    from anno.library_ui import Library,restore_default
    from tests.test_library import Server
    import gzip
    import tempfile
    app=QApplication.instance()
    prefs=m.workspace.prefs
    def wait(w):
        deadline=time.monotonic()+12
        while w.job and time.monotonic()<deadline:
            app.processEvents()
            time.sleep(.01)
        app.processEvents()
        assert not w.job,w.status.text()
    lib.Client()  # packaged TLS trust store must be present even on an offline test host
    with tempfile.TemporaryDirectory(dir=directory,prefix='한글 DB ') as folder:
        source=Server()
        refs={k:source.add(k,gzip.compress(data) if k in ('db','meta','pfam') else data)
              for k,data in [('db',b'>sp|DEMO|gene\nMAGG'),('meta',b'ID   DEMO'),('pfam',b'HMMER3/f'),
                             ('obo',b'data-version: releases/2026-01-01\n[Term]\nid: GO:0000001\n'),
                             ('pfam2go',b'!version date: 2026/01/01\nPfam:PF00001')]}
        prefs.setValue('reference_folder',folder)
        w=Library(m.workspace)
        w.ticks['db'].click()
        assert not w.ticks['meta'].isChecked()
        w.ticks['meta'].click()
        assert w.ticks['db'].isChecked()
        original=lib.Client,lib.catalog
        try:
            lib.Client=lambda:source
            lib.catalog=lambda *args:refs
            w.check.click()
            wait(w)
            assert w.refs==refs
            w.start.click()
            wait(w)
            assert w.bar.value()==1000 and w.apply.isEnabled(),w.status.text()
            w.verify.click()
            wait(w)
            assert w.bar.value()==1000
            path=lib.location(folder,refs['obo'])
            path.write_bytes(path.read_bytes()[:-1]+b'?')
            w.verify.click()
            wait(w)
            assert not w.apply.isEnabled(),w.status.text()
            w.start.click()
            wait(w)
            assert w.apply.isEnabled(),w.status.text()
            w.apply.click()
            assert m.config().policy=='d' and len(m.config().library)==5
            m.workspace.active=None
            m.files['db'].clear()
            restore_default(m.workspace)
            assert len(m.config().library)==5
            assert len(source.requests)==6
            w.forget()
            assert not prefs.contains('reference_default')
        finally:
            lib.Client,lib.catalog=original
            prefs.remove('reference_folder')
            prefs.remove('reference_default')
