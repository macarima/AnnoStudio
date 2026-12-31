import unittest
from unittest.mock import patch
from pathlib import Path
import tempfile
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from anno import figures,projects


def read_sheet(z,index):
    sheet=ET.fromstring(z.read(f'xl/worksheets/sheet{index}.xml'))
    assert not sheet.findall('.//{*}f')
    return [[''.join(cell.itertext()) for cell in r] for r in sheet.findall('.//{*}row')]


class Members(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path=Path(tmp.name)/'test.xlsx'
        self.ids=[f'XP_{i:09d}.1' for i in range(2600)]
        self.fig=figures.Figure('slim','Slim','','',('GO','proteins','IDs'),
            [('GO:0000001',len(self.ids),','.join(self.ids)),('GO:0000002',1,'=synthetic')],[(1,)])
    def test_large(self):
        figures.table(self.path,self.fig)
        with ZipFile(self.path) as z:
            self.assertEqual(read_sheet(z,1)[1],['GO:0000001','2600','Members'])
            self.assertEqual(read_sheet(z,3)[-2][2],'members')
            members=read_sheet(z,2)
            self.assertEqual([r[1] for r in members[1:-1]],self.ids)
            self.assertEqual(members[-1],['GO:0000002','=synthetic'])
        self.assertEqual(self.fig.rows[0][-1],','.join(self.ids))

    def test_rolling_and_zero(self):
        self.fig.headers=('GO','k','study_IDs')
        self.fig.rows=[('a',4,'A,B,C,D'),('b',0,'')]
        with patch.object(figures,'EXCEL_ROWS',4),patch.object(figures,'separate_members',return_value=2):
            figures.table(self.path,self.fig)
        with ZipFile(self.path) as z:
            self.assertEqual(read_sheet(z,2)[-1],['a','C'])
            self.assertEqual(read_sheet(z,3)[1],['a','D'])
            self.assertEqual(read_sheet(z,1)[1][-1],'Members, Members_2')

    def test_no_cutoff(self):
        self.fig.rows=[('GO:0000001',1,'A'*32767)]
        figures.table(self.path,self.fig)
        with ZipFile(self.path) as z:
            self.assertEqual(len(read_sheet(z,1)[1][-1]),32767)
        saved=self.path.read_bytes()
        self.fig.rows=[('GO:0000001',2,'A'*32768)]
        with self.assertRaises(ValueError):
            projects.atomic(self.path,lambda p:figures.table(p,self.fig))
        self.assertEqual(self.path.read_bytes(),saved)
