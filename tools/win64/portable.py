"""Build the portable x64 ZIP with LLVM tools. No Windows SDK or system changes."""
from pathlib import Path
import json
import hashlib
import shutil
import struct
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'tools'))
sys.path.insert(0,str(ROOT))
from anno import __version__
import icon
CACHE=ROOT/'.check/win'
OUT=ROOT/'dist'/__version__/'windows'
NAME=f'AnnoStudio-{__version__}-preview3-windows-x64'
QT={'QtCore.pyd','QtGui.pyd','QtSvg.pyd','QtWidgets.pyd','Qt6Core.dll','Qt6Gui.dll','Qt6Widgets.dll',
    'Qt6Svg.dll','pyside6.abi3.dll','plugins/platforms/qwindows.dll','plugins/platforms/qoffscreen.dll',
    'plugins/imageformats/qtiff.dll','plugins/imageformats/qico.dll','plugins/imageformats/qsvg.dll',
    'plugins/imageformats/qjpeg.dll','plugins/iconengines/qsvgicon.dll','plugins/styles/qmodernwindowsstyle.dll',
    'translations/qtbase_ko.qm','translations/qtbase_en.qm'}


def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def download(entry):
    url=entry['url']
    p=CACHE/url.rsplit('/',1)[1]
    if not p.exists():
        import certifi,ssl
        with urllib.request.urlopen(url,context=ssl.create_default_context(cafile=certifi.where()),timeout=90) as r:
            data=r.read()
        if hashlib.sha256(data).hexdigest()!=entry['sha256']:raise ValueError(url)
        p.write_bytes(data)
    if digest(p)!=entry['sha256']:raise ValueError(str(p))
    return p


def keep(x):
    if x.startswith('PySide6/'):
        name=x[8:]
        return name in QT or ('/' not in name and (name.endswith('.py') or name.startswith(('concrt','vcruntime','msvcp'))))
    return not x.startswith(('pyhmmer/tests/','psutil/tests/','shiboken6/include/')) and not x.endswith(('.pyi','.lib','.exp'))


def stage(root):
    app=root/'app'
    runtime=root/'runtime'
    for d in ('anno','resources','licenses','tests','examples'):
        shutil.copytree(ROOT/d,app/d,ignore=shutil.ignore_patterns('__pycache__','.DS_Store','*.pyc'))
    shutil.copy2(HERE/'anno_start.py',app)
    shutil.copy2(ROOT/'LICENSE',app/'licenses'/'LICENSE')
    shutil.copy2(HERE/'packages.json',app/'licenses/windows-packages.json')
    for entry in json.loads((HERE/'packages.json').read_text()):
        archive=download(entry)
        dest=app/'engines' if archive.name=='diamond-windows.zip' else runtime
        with zipfile.ZipFile(archive) as z:
            for x in z.namelist():
                if not x.endswith('/') and keep(x):
                    z.extract(x,dest)
    for filename in ('msvcp140.dll','msvcp140_1.dll','vcruntime140.dll','vcruntime140_1.dll'):
        shutil.copy2(runtime/'PySide6'/filename,app/'engines'/filename)
    (runtime/'python313._pth').write_bytes(b'python313.zip\r\n.\r\n..\\app\r\n')
    (runtime/'qt.conf').write_text('[Paths]\nPrefix=PySide6\nPlugins=plugins\nTranslations=translations\n',encoding='ascii')
    shutil.copy2(HERE/'WINDOWS.md',root/'README-Windows.txt')


def launcher(root,tmp):
    import os
    os.chdir(tmp)
    icon.icon()
    sizes=[16,32,64,128,256]
    bits=[(tmp/'build/AnnoStudio.iconset'/('icon_32x32@2x.png' if n==64 else f'icon_{n}x{n}.png')).read_bytes() for n in sizes]
    headers=struct.pack('<HHH',0,1,len(bits))
    pos=6+16*len(bits)
    for n,data in zip(sizes,bits):
        headers+=struct.pack('<BBBBHHII',n%256,n%256,0,0,1,32,len(data),pos)
        pos+=len(data)
    Path('AnnoStudio.ico').write_bytes(headers+b''.join(bits))
    shutil.copy2('AnnoStudio.ico',root/'app')
    shutil.copy2(HERE/'app.rc','app.rc')
    def run(*args):
        subprocess.run(args,check=True)
    for dll,functions in [('kernel32','GetModuleFileNameW CreateProcessW CloseHandle WaitForSingleObject GetExitCodeProcess ExitProcess'),
                          ('user32','MessageBoxW')]:
        Path(dll+'.def').write_text('LIBRARY '+dll+'.dll\nEXPORTS\n'+'\n'.join(functions.split())+'\n')
        run('llvm-dlltool','-m','i386:x86-64','-d',dll+'.def','-l',dll+'.lib')
    run('llvm-rc','/FO','app.res','app.rc')
    run('llvm-cvtres','/machine:x64','/out:resources.obj','app.res')
    run('clang','--target=x86_64-pc-windows-msvc','-Oz','-ffreestanding','-fno-stack-protector','-c',HERE/'launcher.c','-o','app.obj')
    run('lld-link','/entry:start','/nodefaultlib','/subsystem:windows,6.02','/machine:x64','/dynamicbase','/nxcompat',
        '/out:AnnoStudio.exe','app.obj','resources.obj','kernel32.lib','user32.lib')
    shutil.copy2('AnnoStudio.exe',root)
    os.chdir(ROOT)


def package():
    import os
    os.chdir(ROOT)
    CACHE.mkdir(exist_ok=True,parents=True)
    OUT.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=CACHE) as folder:
        work=Path(folder)
        root=work/'AnnoStudio'
        stage(root)
        launcher(root,work)
        package=OUT/(NAME+'.zip')
        with zipfile.ZipFile(package,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for p in sorted(root.rglob('*')):
                if p.is_file():
                    z.write(p,p.relative_to(work))
        with zipfile.ZipFile(package) as z:
            assert not z.testzip()
        print(package,package.stat().st_size)
        (OUT/'SHA256SUMS.txt').write_text(f'{digest(package)}  {package.name}\n',encoding='ascii')


if __name__=='__main__':
    package()
