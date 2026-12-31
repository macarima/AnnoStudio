import unittest
from unittest.mock import patch
from anno import engine


class WindowsSearch(unittest.TestCase):
    def test_delayed_release(self):
        error=PermissionError('sharing violation')
        error.winerror=32
        with patch.object(engine.tempfile,'TemporaryDirectory') as temp,patch.object(engine.time,'sleep'):
            cleanup=temp.return_value.cleanup
            cleanup.side_effect=[error,error,None]
            with engine.search_directory('cache') as path:
                self.assertEqual(path,temp.return_value.name)
            self.assertEqual(cleanup.call_count,3)

    def test_real_error_visible(self):
        with patch.object(engine.tempfile,'TemporaryDirectory') as temp:
            cleanup=temp.return_value.cleanup
            cleanup.side_effect=PermissionError('access')
            with self.assertRaises(PermissionError):
                with engine.search_directory('cache'):
                    pass
            self.assertEqual(cleanup.call_count,1)
