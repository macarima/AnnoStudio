"""Draw the AnnoStudio application glyph with Qt for the macOS build."""
import struct
from pathlib import Path
from PySide6.QtCore import Qt,QPointF
from PySide6.QtGui import QColor,QImage,QPainter,QPen

def icon():
    folder=Path('build/AnnoStudio.iconset')
    folder.mkdir(parents=True,exist_ok=True)
    for base in [16,32,128,256,512]:
        for factor in [1,2]:
            size=base*factor
            bitmap=QImage(size,size,QImage.Format_ARGB32)
            bitmap.fill(Qt.transparent)
            p=QPainter(bitmap)
            p.setRenderHint(QPainter.Antialiasing)
            p.scale(size/512,size/512)
            p.setBrush(QColor('#132d40'))
            p.setPen(Qt.NoPen)
            p.drawRoundedRect(41,41,430,430,92,92)
            def line(x,y,u,v,width,color):
                p.setPen(QPen(QColor(color),width,Qt.SolidLine,Qt.RoundCap))
                p.drawLine(QPointF(x,y),QPointF(u,v))
            line(142,376,251,137,45,'#e5f2fb')
            line(262,137,370,376,45,'#e5f2fb')
            line(135,296,380,296,10,'#64dcc5')
            for x,u in [(128,184),(233,259),(308,378)]:
                line(x,296,u,296,36,'#64dcc5')
            p.end()
            suffix='@2x' if factor==2 else ''
            bitmap.save(str(folder/f'icon_{base}x{base}{suffix}.png'))
    def chunk(kind, data):
        return struct.pack('>4sI',kind.encode(),len(data)+8)+data
    types=['icp4','ic11','icp5','ic12','ic07','ic13','ic08','ic14','ic09','ic10']
    parts=[(folder/f'icon_{n}x{n}{suffix}.png').read_bytes()
           for n in [16,32,128,256,512] for suffix in ['', '@2x']]
    Path('build/AnnoStudio.icns').write_bytes(
        chunk('icns',b''.join(chunk(k,data) for k,data in zip(types,parts))))
    return 'build/AnnoStudio.icns'
