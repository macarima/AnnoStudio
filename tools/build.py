"""Build on each target OS from that OS's venv. Reference downloads require an explicit user action."""
from pathlib import Path
import os
import sys
import hashlib
import subprocess
import tarfile
import urllib.request
import zipfile
import io

root=Path(__file__).resolve().parents[1]
os.chdir(root)
mac=sys.platform=='darwin'
if not (mac or os.name=='nt'):
    raise SystemExit('Build with native Windows x64 or macOS Python.')
archive,checksum=('diamond-macos.tar.gz','54833526a67f4892cb75674ddabea885850fa6d36468dd1a6a0373f4ca9b81cf') if mac else (
    'diamond-windows.zip','72c38e1bf0e0822389f72192ec284479ea8df92ad89435b38a38a04e412006b3')
binary=Path('engines')/('diamond' if mac else 'diamond.exe')
binary.parent.mkdir(exist_ok=True)
if not binary.exists():
    with urllib.request.urlopen('https://github.com/bbuchfink/diamond/releases/download/v2.2.9/'+archive) as resp:
        payload=resp.read()
    if hashlib.sha256(payload).hexdigest()!=checksum:
        raise ValueError('Invalid DIAMOND archive digest')
    if mac:
        with tarfile.open(fileobj=io.BytesIO(payload)) as ar:
            binary.write_bytes(ar.extractfile('diamond').read())
        binary.chmod(0o755)
    else:
        with zipfile.ZipFile(io.BytesIO(payload)) as ar:
            for name in ar.namelist():
                leaf=Path(name).name
                if leaf=='diamond.exe' or leaf.lower().endswith('.dll'):
                    (binary.parent/leaf).write_bytes(ar.read(name))
subprocess.run([str(binary.resolve()),'version'],check=True)
os.environ['PYINSTALLER_CONFIG_DIR']=str(root/'build'/'cache')
args=[sys.executable,'-m','PyInstaller','--windowed','--onedir','--name','AnnoStudio',
      '--add-data','anno/style.qss:anno','--add-data','examples:examples',
      '--add-data','licenses:licenses','--add-data','resources:resources',
      '--add-data','LICENSE:licenses',
      '--collect-data','certifi','--exclude-module','pyhmmer.tests','--add-binary',str(binary)+':engines']
import pyhmmer
# Cython dynamically imports platform modules from a namespace package.
for name in sorted(sys.modules):
    if name.startswith('pyhmmer.'):
        args+=['--hidden-import',name]
for dll in binary.parent.glob('*.dll'):
    args+=['--add-binary',str(dll)+':engines']
if mac:
    from icon import icon
    args+=["--icon",icon()]
    args+=['--osx-bundle-identifier','org.macarima.annostudio.v070']
args+=sys.argv[1:]+['main.py']
subprocess.run(args,check=True)

if mac:
    import argparse
    import plistlib
    import runpy
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--distpath',default='dist')
    out = Path(parser.parse_known_args()[0].distpath)/'AnnoStudio.app'
    version = runpy.run_path(str(root/'anno/__init__.py'))['__version__']
    plist = out/'Contents'/'Info.plist'
    meta = plistlib.loads(plist.read_bytes())
    meta.update(CFBundleShortVersionString=version,CFBundleVersion=version)
    plist.write_bytes(plistlib.dumps(meta))
    subprocess.run(['codesign','--force','--sign','-',str(out)],check=True)
    subprocess.run(['codesign','--verify','--deep','--strict',str(out)],check=True)
