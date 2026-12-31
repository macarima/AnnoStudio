import os
from anno.ui import create, Main

if __name__ == '__main__':
    if os.environ.get('ANNOSTUDIO_SELF_TEST') == '1':
        import tempfile
        from tests.gui import smoke
        os.environ['QT_QPA_PLATFORM']='offscreen'
        with tempfile.TemporaryDirectory(prefix='AnnoStudio Test ') as out:
            smoke(out)
        raise SystemExit(0)
    app = create()
    window = Main()
    window.show()
    raise SystemExit(app.exec())
