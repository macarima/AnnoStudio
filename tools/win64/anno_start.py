"""Portable Windows GUI startup and opt-in packaged diagnostics."""
from pathlib import Path
import os
import sys
import tempfile
import traceback

APP=Path(__file__).resolve().parent
RUNTIME=APP.parent/'runtime'
TEST=os.getenv('ANNOSTUDIO_SELF_TEST')=='1'


def start():
    qt=RUNTIME/'PySide6'
    os.environ['QT_PLUGIN_PATH']=str(qt/'plugins')
    os.environ['QT_QPA_PLATFORM_PLUGIN_PATH']=str(qt/'plugins/platforms')
    os.environ['QT_QPA_PLATFORM']='offscreen' if TEST else 'windows'
    handles=[os.add_dll_directory(str(RUNTIME/d)) for d in ('PySide6','shiboken6','pyhmmer.libs')]
    sys.annostudio_portable=APP.parent
    if TEST:
        from tests.gui import smoke
        with tempfile.TemporaryDirectory(prefix='AnnoStudio 한글 Test ') as out:
            smoke(out)
        return 0
    import ctypes
    ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID('macarima.AnnoStudio.070')
    from anno.ui import create,Main
    from PySide6.QtGui import QIcon
    gui=create()
    gui.setWindowIcon(QIcon(str(APP/'AnnoStudio.ico')))
    window=Main()
    window.show()
    return gui.exec()


if __name__=='__main__':
    try:
        if TEST:
            import contextlib
            with (Path(tempfile.gettempdir())/'AnnoStudio-self-test.log').open('w',encoding='utf-8') as log:
                with contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
                    code=start()
                    print('AnnoStudio Windows self-test OK')
        else:
            code=start()
    except Exception:
        detail=traceback.format_exc()
        try:
            path=Path(tempfile.gettempdir())/'AnnoStudio-startup.log'
            path.write_text(detail,encoding='utf-8')
            detail=str(path)+'\n\n'+detail[-900:]
        except OSError:
            pass
        if not TEST:
            import ctypes
            ctypes.windll.user32.MessageBoxW(None,detail,'AnnoStudio',0x10)
        code=1
    raise SystemExit(code)
