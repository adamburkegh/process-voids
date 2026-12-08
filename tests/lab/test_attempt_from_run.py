"""
Turning one run's output into an attempt directory.

`lab.run` writes a single CSV covering every log it ran, plus a
timings companion. A snapshot's attempt directory holds one file per
log, the shape `lab.publish_results` already publishes and
`lab.compose_snapshot` already reads. These tests pin the translation:
the split is by the `log` column, the published name is the registered
log id rather than the XES stem, and the directory comes out with the
note and `runs.csv` that make it composable.
"""

import csv
import tempfile
import unittest
from pathlib import Path

from lab.compose_snapshot import compose, materialise_attempt

RAW_HEADER = ('log,combo,degradation_dim,degradation_level,voidsalign4,'
              'elapsed_s,tree_cache_file')
RAW_ROWS = [
    'rtfm,toothpaste_noise10,trace,0.0,0.10,12.5,rtfm__toothpaste_noise10.pkl',
    'rtfm,toothpaste_noise10,trace,0.1,0.20,12.6,rtfm__toothpaste_noise10.pkl',
    'BPI_Challenge_2013_closed_problems,toothpaste_noise10,trace,0.0,0.30,40.1,x.pkl',
]
TIMINGS_HEADER = ('log,combo,degradation_dim,degradation_level,metric_or_stage,'
                  'seconds,rows,status')
TIMINGS_ROWS = [
    'rtfm,toothpaste_noise10,trace,0.0,voidsalign4,0.03,1,ok',
    'rtfm,toothpaste_noise10,trace,0.0,dv,8.20,1,ok',
    'BPI_Challenge_2013_closed_problems,toothpaste_noise10,trace,0.0,voidsalign4,0.04,1,ok',
]


class MaterialiseTest(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.raw = self.root / 'r2_voidsalign4_20261128-010000.csv'
        self.raw.write_text('\n'.join([RAW_HEADER] + RAW_ROWS) + '\n', encoding='utf-8')
        timings = self.root / 'r2_voidsalign4_20261128-010000_timings.csv'
        timings.write_text('\n'.join([TIMINGS_HEADER] + TIMINGS_ROWS) + '\n',
                           encoding='utf-8')
        self.attempt = self.root / '20261126' / 'r2'

    def test_one_result_file_per_log_named_by_registered_log_id(self):
        """The log column holds the XES stem; published files use the
        id lab.params registers, which is what September's snapshot and
        the plot commands both name."""
        materialise_attempt(self.raw, self.attempt)
        written = sorted(p.name for p in self.attempt.glob('*.csv'))
        self.assertIn('rtfm.csv', written)
        self.assertIn('bpi2013_closed_problems.csv', written)

    def test_each_log_gets_only_its_own_rows(self):
        materialise_attempt(self.raw, self.attempt)
        with (self.attempt / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(row['log'] == 'rtfm' for row in rows))

    def test_a_timings_file_is_written_per_log(self):
        materialise_attempt(self.raw, self.attempt)
        self.assertTrue((self.attempt / 'rtfm_timings.csv').exists())
        self.assertTrue((self.attempt / 'bpi2013_closed_problems_timings.csv').exists())

    def test_the_attempt_carries_a_note_and_runs_csv(self):
        materialise_attempt(self.raw, self.attempt)
        self.assertTrue((self.attempt / 'runs.csv').exists())
        note = (self.attempt / 'README.md').read_text(encoding='utf-8')
        self.assertIn('r2', note)
        self.assertIn(self.raw.name, note)

    def test_the_note_records_no_machine_local_path(self):
        """The repo is public; a run's absolute output path is not."""
        materialise_attempt(self.raw, self.attempt)
        note = (self.attempt / 'README.md').read_text(encoding='utf-8')
        self.assertNotIn(':/', note)
        self.assertNotIn(':\\', note)

    def test_the_materialised_attempt_composes(self):
        """The point of the shape: a run becomes an attempt and the
        snapshot recomposes with no hand steps in between."""
        materialise_attempt(self.raw, self.attempt)
        document = compose(self.attempt.parent)
        self.assertEqual(document['attempts']['r2']['cells'], 3)

    def test_several_run_csvs_make_one_attempt(self):
        """One logical attempt can be several lab.run invocations - the
        main grid and the claims fixture, say - so the directory is
        built from all of them at once rather than overwritten by the
        second."""
        other = self.root / 'r2_claims_20261128-030000.csv'
        other.write_text('\n'.join([
            RAW_HEADER,
            'claims,claims_known,loop_block,0.0,0.44,3.1,claims.pkl']) + '\n',
            encoding='utf-8')
        (self.root / 'r2_claims_20261128-030000_timings.csv').write_text('\n'.join([
            TIMINGS_HEADER,
            'claims,claims_known,loop_block,0.0,voidsalign4,0.02,1,ok']) + '\n',
            encoding='utf-8')
        materialise_attempt([self.raw, other], self.attempt)
        written = sorted(p.name for p in self.attempt.glob('*.csv'))
        self.assertIn('rtfm.csv', written)
        self.assertIn('claims.csv', written)
        note = (self.attempt / 'README.md').read_text(encoding='utf-8')
        self.assertIn(other.name, note)

    def test_a_missing_timings_companion_is_an_error(self):
        lonely = self.root / 'no_timings.csv'
        lonely.write_text('\n'.join([RAW_HEADER] + RAW_ROWS) + '\n', encoding='utf-8')
        with self.assertRaises(Exception):
            materialise_attempt(lonely, self.root / '20261126' / 'r9')


if __name__ == '__main__':
    unittest.main()
