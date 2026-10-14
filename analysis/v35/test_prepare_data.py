"""Small standard-library tests for the public input preparation helper."""
from pathlib import Path
import tempfile
import unittest
from prepare_data import safe_relative, sha256, verify_files

class PreparationTests(unittest.TestCase):
    def test_unsafe_names_rejected(self):
        for name in ('../escape','/absolute','x/../../escape','C:/file','x\\file',''):
            with self.subTest(name=name), self.assertRaises(ValueError):
                safe_relative(name)

    def test_relative_name_accepted(self):
        self.assertEqual(safe_relative('module/metric.csv').as_posix(),'module/metric.csv')

    def test_exact_verification_and_tamper_rejection(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            (root/'value.txt').write_bytes(b'original\n')
            manifest={'value.txt':{'bytes':9,'sha256':sha256(root/'value.txt')}}
            verify_files(root,manifest,exact=True)
            (root/'value.txt').write_bytes(b'modified\n')
            with self.assertRaises(ValueError): verify_files(root,manifest,exact=True)
            self.assertEqual((root/'value.txt').read_bytes(),b'modified\n')

    def test_extra_files_rejected_without_removal(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            (root/'extra.txt').write_bytes(b'keep')
            with self.assertRaises(ValueError): verify_files(root,{},exact=True)
            self.assertTrue((root/'extra.txt').is_file())

if __name__=='__main__': unittest.main()
