"""Native Windows x64 build, functional checks and local packaging only."""
import hashlib
import os
from pathlib import Path
import platform
import runpy
import subprocess
import sys
import zipfile


def main():
    if sys.platform!='win32' or platform.machine().upper() not in ('AMD64','X86_64'):
        raise SystemExit('Requires Windows x64 and a native Python environment.')
    root=Path(__file__).resolve().parents[1]
    os.chdir(root)
    version=runpy.run_path('anno/__init__.py')['__version__']
    out=root/'dist'/version/'windows'
    subprocess.run([sys.executable,'tools/build.py','--distpath',str(out),'--noconfirm'],check=True)
    subprocess.run([sys.executable,'-m','unittest','discover','-v'],check=True)
    env=dict(os.environ,ANNOSTUDIO_SELF_TEST='1',QT_QPA_PLATFORM='offscreen')
    subprocess.run([str(out/'AnnoStudio'/'AnnoStudio.exe')],env=env,check=True,timeout=240)
    package=out/f'AnnoStudio-{version}-preview3-windows-x64.zip'
    with zipfile.ZipFile(package,'w',zipfile.ZIP_DEFLATED) as z:
        for path in sorted((out/'AnnoStudio').rglob('*')):
            if path.is_file():
                z.write(path,path.relative_to(out))
    with zipfile.ZipFile(package) as z:
        if z.testzip() is not None:
            raise ValueError('Archive validation failed')
    checksum=hashlib.sha256(package.read_bytes()).hexdigest()
    (out/'SHA256SUMS.txt').write_text(f'{checksum}  {package.name}\n',encoding='ascii')
    print(package)


if __name__=='__main__':
    main()
