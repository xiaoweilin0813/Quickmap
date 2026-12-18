"""v3.6.3 speed-regression checks: default threads and parallel export parity."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from qm3 import config, figure2, figure_style


class DefaultThreads(unittest.TestCase):
    def test_env_override_and_cap(self):
        with patch.dict(os.environ, {'QUICKMAP_THREADS': '3'}):
            self.assertEqual(config.default_threads(), 3)
        with patch.dict(os.environ, {'QUICKMAP_THREADS': ''}):
            n = config.default_threads()
            self.assertGreaterEqual(n, 1)
            self.assertLessEqual(n, 8)


class ParallelExportParity(unittest.TestCase):
    def test_parallel_export_matches_sequential(self):
        if os.name != 'posix' or not hasattr(os, 'fork'):
            self.skipTest('fork export is POSIX-only; Windows uses sequential path')
        plt = figure2._mpl()[0]
        tmp = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        fig = plt.figure(figsize=(2, 1))
        fig.text(0.1, 0.5, 'Quickmap parity')
        try:
            with patch.dict(os.environ, {'QUICKMAP_PARALLEL_EXPORT': '0'}):
                a = figure_style.save_figure(fig, str(base / 'seq'), 'parity')
            with patch.dict(os.environ, {'QUICKMAP_PARALLEL_EXPORT': '1'}):
                b = figure_style.save_figure(fig, str(base / 'par'), 'parity')
            for pa, pb in zip(a, b):
                self.assertTrue(Path(pa).is_file() and Path(pb).is_file())
                if pa.endswith('.png'):
                    self.assertEqual(Path(pa).read_bytes(), Path(pb).read_bytes())
                else:
                    self.assertEqual(Path(pa).stat().st_size, Path(pb).stat().st_size)
        finally:
            plt.close(fig)


if __name__ == '__main__':
    unittest.main()
