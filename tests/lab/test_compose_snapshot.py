"""
Composing a published snapshot from its raw attempt directories.

A snapshot directory holds one `r<n>` directory per run that
contributed to it - parallel partial attempts, not sequential versions -
plus a derived top level. The raw directories are kept exactly as the
runs wrote them; everything readers are meant to use is composed from
them, so a column named for a superseded definition is renamed on the
way out rather than edited in place.

The tests here are about that boundary: the raw files are never
touched, the composed headers carry current registry ids, and a
disagreement between two attempts about the same cell stops the
compose instead of being silently resolved.
"""

import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from lab.compose_snapshot import (
    PIPELINE_STAGES, ComposeError, compose, current_id, normalise_columns)

HEADER = 'log,combo,degradation_dim,degradation_level,voidsalign3,voidsat2'
ROW_A = 'rtfm,toothpaste_noise10,trace,0.0,0.25,0.5'
ROW_B = 'rtfm,toothpaste_noise10,trace,0.1,0.30,0.6'


class CurrentIdTest(unittest.TestCase):

    def test_a_live_id_is_its_own_current_id(self):
        self.assertEqual(current_id('voidsat2'), 'voidsat2')

    def test_a_retired_id_resolves_to_its_replacement(self):
        self.assertEqual(current_id('voidsalign3'), 'voidsalign4')

    def test_the_chain_is_followed_to_the_end(self):
        """voidsalign -> voidsalign2 -> voidsalign3 -> voidsalign4."""
        self.assertEqual(current_id('voidsalign'), 'voidsalign4')

    def test_a_retired_id_with_no_replacement_keeps_its_own_name(self):
        """salign_coverage is retired with nothing to normalise to, so
        the emitted name stands - renaming it would invent an id."""
        self.assertEqual(current_id('salign_coverage'), 'salign_coverage')

    def test_an_unregistered_id_is_an_error_not_a_passthrough(self):
        """The registry is the dictionary for every result column; a
        column it doesn't know cannot be published as though it were
        understood."""
        with self.assertRaises(ComposeError):
            current_id('voidsalign9')

    def test_administrative_columns_are_not_metric_ids(self):
        for column in ('log', 'combo', 'degradation_level', 'elapsed_s'):
            self.assertEqual(current_id(column), column)

    def test_a_pipeline_stage_is_not_a_metric_id(self):
        """Timings name stages as well as metrics. A stage produces no
        column, so it has no registry entry and must not be renamed."""
        for stage in ('dv', 'classical', 'aligned_duration_cache'):
            self.assertEqual(current_id(stage), stage)

    def test_every_stage_in_the_published_timings_is_declared(self):
        """Drift test: a stage the pipeline emits but PIPELINE_STAGES
        does not name would stop a compose at publish time, which is the
        worst moment to discover it."""
        import csv
        from lab.metric_registry import METRICS
        timings = sorted(Path('results').glob('*/*/*_timings.csv'))
        timings += sorted(Path('results').glob('*/*_timings.csv'))
        if not timings:
            self.skipTest('no published timings in this checkout')
        emitted = set()
        for path in timings:
            with path.open(newline='', encoding='utf-8') as handle:
                for row in csv.DictReader(handle):
                    emitted.add(row['metric_or_stage'])
        undeclared = sorted(
            v for v in emitted if v not in METRICS and v not in PIPELINE_STAGES)
        self.assertEqual(undeclared, [])


class NormaliseColumnsTest(unittest.TestCase):

    def test_renames_are_reported_alongside_the_new_columns(self):
        columns, renames = normalise_columns(
            ['log', 'degradation_level', 'voidsalign3', 'voidsat2'])
        self.assertEqual(columns, ['log', 'degradation_level', 'voidsalign4', 'voidsat2'])
        self.assertEqual(renames, {'voidsalign3': 'voidsalign4'})

    def test_a_header_already_current_reports_no_renames(self):
        _, renames = normalise_columns(['log', 'voidsalign4'])
        self.assertEqual(renames, {})

    def test_two_columns_normalising_to_one_id_is_an_error(self):
        """voidsalign3 and voidsalign4 side by side would collide into a
        single column, silently dropping one metric's values."""
        with self.assertRaises(ComposeError):
            normalise_columns(['log', 'voidsalign3', 'voidsalign4'])


class RetiredColumnTest(unittest.TestCase):
    """
    A metric retired with no replacement is not an id current at
    compose time, so the composed snapshot does not carry it.

    It survives in whatever cells the attempts that predate the
    retirement happened to measure, which is a fraction of the grid -
    present enough to look usable, inconsistent enough to mislead, and
    under a name whose meaning has changed since an earlier snapshot
    used it. The raw attempts still hold it.
    """

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / '20261126'
        self.root.mkdir(parents=True)

    def _attempt(self, name, body):
        directory = self.root / name
        directory.mkdir(parents=True, exist_ok=True)
        (directory / 'rtfm.csv').write_text(body + '\n', encoding='utf-8')
        (directory / 'README.md').write_text(f'# {name}\n', encoding='utf-8')
        return directory

    def test_a_retired_id_with_no_replacement_is_dropped(self):
        self._attempt('r1', '\n'.join([
            HEADER + ',salign_coverage', ROW_A + ',0.44']))
        compose(self.root)
        header = (self.root / 'csv' / 'rtfm.csv').read_text(
            encoding='utf-8').splitlines()[0]
        self.assertNotIn('salign_coverage', header)

    def test_live_and_superseded_metrics_are_still_carried(self):
        self._attempt('r1', '\n'.join([
            HEADER + ',salign_coverage', ROW_A + ',0.44']))
        compose(self.root)
        header = (self.root / 'csv' / 'rtfm.csv').read_text(
            encoding='utf-8').splitlines()[0]
        self.assertIn('voidsalign4', header)
        self.assertIn('voidsat2', header)

    def test_the_manifest_names_each_dropped_column_and_its_reach(self):
        self._attempt('r1', '\n'.join([
            HEADER + ',salign_coverage', ROW_A + ',0.44', ROW_B + ',']))
        compose(self.root)
        manifest = json.loads(
            (self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertEqual(manifest['dropped_columns'],
                         {'salign_coverage': {'cells_with_a_value': 1,
                                              'reason': 'retired, no replacement'}})

    def test_a_snapshot_with_nothing_to_drop_records_an_empty_map(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        manifest = json.loads(
            (self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertEqual(manifest['dropped_columns'], {})

    def test_the_raw_attempt_keeps_the_retired_column(self):
        raw = self._attempt('r1', '\n'.join([
            HEADER + ',salign_coverage', ROW_A + ',0.44'])) / 'rtfm.csv'
        before = raw.read_bytes()
        compose(self.root)
        self.assertEqual(raw.read_bytes(), before)
        self.assertIn('salign_coverage', raw.read_text(encoding='utf-8'))

    def test_timings_still_report_the_retired_metric(self):
        """Timings are a log of work done, one row per attempt rather
        than per cell. The time a retired metric took to compute is
        still a fact about that run."""
        directory = self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        (directory / 'rtfm_timings.csv').write_text(
            'log,combo,degradation_dim,degradation_level,metric_or_stage,seconds\n'
            'rtfm,toothpaste_noise10,trace,0.0,salign_coverage,0.03\n',
            encoding='utf-8')
        compose(self.root)
        timings = (self.root / 'csv' / 'rtfm_timings.csv').read_text(
            encoding='utf-8')
        self.assertIn('salign_coverage', timings)


class ComposeTest(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / '20261126'

    def _attempt(self, name, body, log='rtfm', note=True):
        directory = self.root / name
        directory.mkdir(parents=True, exist_ok=True)
        (directory / f'{log}.csv').write_text(body + '\n', encoding='utf-8')
        if note:
            (directory / 'README.md').write_text(
                f'# {name}\n\nWhere this came from.\n', encoding='utf-8')
        return directory

    def test_an_attempt_without_a_note_stops_the_compose(self):
        """Each raw directory says where it came from. An attempt that
        doesn't is the start of the next round of archaeology."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]), note=False)
        with self.assertRaises(ComposeError) as caught:
            compose(self.root)
        self.assertIn('README', str(caught.exception))

    def test_timings_metric_names_are_normalised(self):
        directory = self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        (directory / 'rtfm_timings.csv').write_text(
            'log,combo,degradation_dim,degradation_level,metric_or_stage,seconds\n'
            'rtfm,toothpaste_noise10,trace,0.0,voidsalign3,0.03\n', encoding='utf-8')
        compose(self.root)
        timings = (self.root / 'csv' / 'rtfm_timings.csv').read_text(encoding='utf-8')
        self.assertIn('voidsalign4', timings)
        self.assertNotIn('voidsalign3', timings)

    def test_runs_rows_are_concatenated_and_say_which_attempt_they_describe(self):
        for name, log_id in (('r1', 'rtfm'), ('r2', 'bpi2013_closed_problems')):
            directory = self._attempt(name, '\n'.join([HEADER, ROW_A if name == 'r1' else ROW_B]))
            (directory / 'runs.csv').write_text(
                f'log_id,run_timestamp,metrics\n{log_id},2026-11-26T15:00:00,voidsalign3\n',
                encoding='utf-8')
        compose(self.root)
        rows = (self.root / 'csv' / 'runs.csv').read_text(encoding='utf-8').splitlines()
        self.assertIn('attempt', rows[0])
        self.assertEqual(len(rows), 3)
        self.assertTrue(any(row.startswith('r1,') or ',r1' in row for row in rows[1:]))
        self.assertTrue(all('voidsalign3' not in row for row in rows[1:]))

    def test_the_composed_header_carries_current_ids(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        header = (self.root / 'csv' / 'rtfm.csv').read_text(encoding='utf-8').splitlines()[0]
        self.assertIn('voidsalign4', header)
        self.assertNotIn('voidsalign3', header)

    def test_the_raw_attempt_is_left_exactly_as_the_run_wrote_it(self):
        raw = self._attempt('r1', '\n'.join([HEADER, ROW_A])) / 'rtfm.csv'
        before = raw.read_bytes()
        compose(self.root)
        self.assertEqual(raw.read_bytes(), before)

    def test_values_are_carried_through_untouched(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        rows = (self.root / 'csv' / 'rtfm.csv').read_text(encoding='utf-8').splitlines()
        self.assertEqual(rows[1].split(',')[4], '0.25')

    def test_cells_from_several_attempts_are_unioned(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_B]))
        compose(self.root)
        rows = (self.root / 'csv' / 'rtfm.csv').read_text(encoding='utf-8').splitlines()
        self.assertEqual(len(rows), 3)

    def test_identical_overlap_between_attempts_is_allowed(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        rows = (self.root / 'csv' / 'rtfm.csv').read_text(encoding='utf-8').splitlines()
        self.assertEqual(len(rows), 2)

    def test_two_attempts_disagreeing_about_one_cell_stops_the_compose(self):
        """A later-wins rule here would quietly publish one of two
        contradictory measurements. Which is right is a question for a
        person."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A.replace('0.25', '0.99')]))
        with self.assertRaises(ComposeError) as caught:
            compose(self.root)
        self.assertIn('voidsalign4', str(caught.exception))

    def test_attempts_with_different_rosters_union_their_columns(self):
        """A cheap-roster attempt filling cells an expensive one didn't
        reach is the normal case, not an error: the composed file holds
        every column either measured, blank where one didn't."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([
            'log,combo,degradation_dim,degradation_level,voidsalign3',
            'rtfm,toothpaste_noise10,trace,0.1,0.30']))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = {r['degradation_level']: r for r in csv.DictReader(handle)}
        self.assertEqual(rows['0.0']['voidsat2'], '0.5')
        self.assertEqual(rows['0.1']['voidsat2'], '')
        self.assertEqual(rows['0.1']['voidsalign4'], '0.30')

    def test_the_same_cell_measured_twice_may_differ_in_elapsed_time(self):
        """elapsed_s measures the machine, not the process. Two
        attempts timing one cell differently is not a disagreement
        about the result."""
        header = HEADER + ',elapsed_s'
        self._attempt('r1', '\n'.join([header, ROW_A + ',120.5']))
        self._attempt('r2', '\n'.join([header, ROW_A + ',99.1']))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 1)

    def test_the_same_cell_measured_twice_must_still_agree_on_values(self):
        header = HEADER + ',elapsed_s'
        self._attempt('r1', '\n'.join([header, ROW_A + ',120.5']))
        self._attempt('r2', '\n'.join([header, ROW_A.replace('0.25', '0.99') + ',99.1']))
        with self.assertRaises(ComposeError):
            compose(self.root)

    def test_the_same_number_written_two_ways_is_not_a_disagreement(self):
        """A CSV serialises numbers as text, and writers differ: a
        pandas round-trip floats an integer count to `2.0` where
        lab.run wrote `2`. Comparing the text would refuse every
        attempt that passed through a different writer."""
        header = HEADER + ',timed_out_count'
        self._attempt('r1', '\n'.join([header, ROW_A + ',2.0']))
        self._attempt('r2', '\n'.join([header, ROW_A + ',2']))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 1)

    def test_trailing_zeroes_in_a_metric_value_are_not_a_disagreement(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A.replace(',0.25,', ',0.2500,')]))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            self.assertEqual(len(list(csv.DictReader(handle))), 1)

    def test_a_difference_above_the_tolerance_still_stops_the_compose(self):
        """The tolerance absorbs summation-order noise, not a metric
        that moved. 4e-10 relative is far above anything reordering a
        sum produces."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A.replace(',0.25,', ',0.2500000001,')]))
        with self.assertRaises(ComposeError):
            compose(self.root)

    def test_summation_order_noise_is_tolerated(self):
        """The real case, from composing 20261126: r1 and r3 computed
        one cell's voidmass bounds from the same cached tree and
        differed in the last decimal place, the aggregation having
        summed over its variants in a different order."""
        self._attempt('r1', '\n'.join([
            HEADER, ROW_A.replace(',0.25,', ',0.1472842716459371,')]))
        self._attempt('r2', '\n'.join([
            HEADER, ROW_A.replace(',0.25,', ',0.147284271645937,')]))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            self.assertEqual(len(list(csv.DictReader(handle))), 1)

    def test_the_manifest_records_the_slack_the_tolerance_actually_used(self):
        """A tolerance nobody can see is a silent fudge. The manifest
        says how many values it absorbed and the largest difference it
        let through, so a reader can judge the margin rather than
        trusting the constant."""
        self._attempt('r1', '\n'.join([
            HEADER, ROW_A.replace(',0.25,', ',0.1472842716459371,')]))
        self._attempt('r2', '\n'.join([
            HEADER, ROW_A.replace(',0.25,', ',0.147284271645937,')]))
        compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        agreement = manifest['agreement']
        self.assertEqual(agreement['tolerated'], 1)
        self.assertLess(agreement['largest']['relative'], agreement['relative_tolerance'])
        self.assertEqual(agreement['largest']['column'], 'voidsalign4')
        self.assertEqual(agreement['largest']['attempts'], 'r1 vs r2')

    def test_attempts_that_agree_exactly_record_no_slack(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertEqual(manifest['agreement']['tolerated'], 0)
        self.assertIsNone(manifest['agreement']['largest'])

    def test_a_non_numeric_value_is_still_compared_as_text(self):
        header = HEADER + ',status'
        self._attempt('r1', '\n'.join([header, ROW_A + ',ok']))
        self._attempt('r2', '\n'.join([header, ROW_A + ',failed']))
        with self.assertRaises(ComposeError) as caught:
            compose(self.root)
        self.assertIn('status', str(caught.exception))

    def test_the_first_attempts_spelling_of_a_number_is_the_one_published(self):
        """Agreeing attempts differ only in formatting, so which text
        reaches the composed file has to be decided rather than left to
        dictionary order."""
        header = HEADER + ',timed_out_count'
        self._attempt('r1', '\n'.join([header, ROW_A + ',2.0']))
        self._attempt('r2', '\n'.join([header, ROW_A + ',2']))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]['timed_out_count'], '2.0')

    def test_a_blank_does_not_contradict_a_measurement(self):
        """A narrow-roster attempt emits the wide columns empty rather
        than omitting them, so blank means `not measured here` exactly
        as a missing column does. Reading it as a rival value would
        refuse every partial re-run of an already-measured cell."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A.replace(',0.5', ',')]))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['voidsat2'], '0.5')

    def test_a_blank_is_filled_whichever_attempt_measured_it(self):
        """Order must not decide: the measurement wins whether it
        arrives before or after the blank."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A.replace(',0.5', ',')]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]['voidsat2'], '0.5')

    def test_a_cell_two_attempts_contributed_to_names_both(self):
        """Once attempts fill each other's blanks a cell's row is not
        from one run, and saying it was would misattribute whichever
        half a reader cared about."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A.replace(',0.5', ',')]))
        self._attempt('r2', '\n'.join([
            'log,combo,degradation_dim,degradation_level,voidsat2',
            'rtfm,toothpaste_noise10,trace,0.0,0.5']))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]['attempt'], 'r1+r2')

    def test_an_attempt_that_only_repeats_what_is_held_is_not_credited(self):
        """A duplicate row adds nothing, so naming it as a contributor
        would overstate what that attempt produced."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]['attempt'], 'r1')

    def test_a_snapshot_with_no_attempt_directories_is_an_error(self):
        self.root.mkdir(parents=True)
        with self.assertRaises(ComposeError):
            compose(self.root)

    def test_the_manifest_records_each_attempt_and_its_renames(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_B]))
        compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertEqual(sorted(manifest['attempts']), ['r1', 'r2'])
        self.assertEqual(manifest['attempts']['r1']['renames'],
                         {'voidsalign3': 'voidsalign4'})
        self.assertEqual(manifest['attempts']['r1']['cells'], 1)

    def test_each_composed_row_names_the_attempt_it_came_from(self):
        """Per-cell provenance belongs on the row being read, not in a
        JSON array a reader has to join by four-field key."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_B]))
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        by_level = {row['degradation_level']: row['attempt'] for row in rows}
        self.assertEqual(by_level, {'0.0': 'r1', '0.1': 'r2'})

    def test_the_manifest_records_counts_not_cell_lists(self):
        """At 590 cells a per-cell list is thousands of lines nobody
        reads; the attempt column carries that fact instead."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertNotIn('contributed_cells', manifest['attempts']['r1'])
        self.assertEqual(manifest['attempts']['r1']['cells'], 1)

    def test_the_manifest_fingerprints_the_ebi_binary(self):
        """`ebi --version` misreports itself, so the binary's digest is
        its identity. Two snapshots agreeing here used one build,
        whatever either of them calls itself."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        with patch('lab.compose_snapshot._ebi_fingerprint',
                   return_value={'sha256': 'abc123', 'bytes': 15720448}):
            compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertEqual(manifest['ebi_binary_at_compose']['sha256'], 'abc123')

    def test_the_manifest_records_no_local_path_for_the_binary(self):
        """The repo is public and the install path is machine-local."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        text = (self.root / 'manifest.json').read_text(encoding='utf-8')
        self.assertNotIn(':/', text)
        self.assertNotIn('\\\\', text)

    def test_an_unavailable_ebi_does_not_stop_the_compose(self):
        """Composing is a file operation; it must not fail because a
        tool it only reports on isn't on PATH."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        with patch('lab.compose_snapshot.shutil.which', return_value=None):
            compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertEqual(manifest['ebi_binary_at_compose']['sha256'], 'unknown')

    def _withdraw(self, *entries):
        (self.root / 'withdrawn.json').write_text(
            json.dumps({'withdrawn': list(entries)}, indent=2),
            encoding='utf-8')

    def test_a_withdrawal_removes_an_attempts_rows_for_those_cells(self):
        """The case this exists for: a run measured cells on a tree
        that was later found to have been re-rolled, and a re-run on
        the right tree supersedes it. The raw attempt still holds what
        it measured; the composed snapshot does not."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A.replace(',0.25,', ',0.99,')]))
        self._withdraw({'attempts': ['r1'],
                        'where': {'combo': 'toothpaste_noise10'},
                        'reason': 'measured on a re-rolled tree'})
        compose(self.root)
        with (self.root / 'csv' / 'rtfm.csv').open(newline='', encoding='utf-8') as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['voidsalign4'], '0.99')
        self.assertEqual(rows[0]['attempt'], 'r2')

    def test_a_withdrawal_without_a_reason_is_refused(self):
        """A withdrawal whose reason is not recorded is indistinguishable
        from quietly dropping inconvenient data."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._withdraw({'attempts': ['r1'],
                        'where': {'combo': 'toothpaste_noise10'}})
        with self.assertRaises(ComposeError) as caught:
            compose(self.root)
        self.assertIn('reason', str(caught.exception))

    def test_a_withdrawal_matching_nothing_is_refused(self):
        """A stale declaration stops protecting anything while still
        looking like it does, so it has to fail loudly."""
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        self._withdraw({'attempts': ['r1'],
                        'where': {'combo': 'no_such_combo'},
                        'reason': 'stale'})
        with self.assertRaises(ComposeError) as caught:
            compose(self.root)
        self.assertIn('no_such_combo', str(caught.exception))

    def test_the_manifest_records_each_withdrawal_and_its_reach(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A, ROW_B]))
        self._attempt('r2', '\n'.join([HEADER, ROW_A.replace(',0.25,', ',0.99,')]))
        self._withdraw({'attempts': ['r1'],
                        'where': {'degradation_level': '0.0'},
                        'reason': 'measured on a re-rolled tree'})
        compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        withdrawn = manifest['withdrawn']
        self.assertEqual(len(withdrawn), 1)
        self.assertEqual(withdrawn[0]['rows'], 1)
        self.assertEqual(withdrawn[0]['reason'], 'measured on a re-rolled tree')

    def test_a_snapshot_with_no_withdrawals_records_an_empty_list(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        manifest = json.loads((self.root / 'manifest.json').read_text(encoding='utf-8'))
        self.assertEqual(manifest['withdrawn'], [])

    def test_recomposing_is_idempotent(self):
        self._attempt('r1', '\n'.join([HEADER, ROW_A]))
        compose(self.root)
        first = (self.root / 'csv' / 'rtfm.csv').read_bytes()
        compose(self.root)
        self.assertEqual((self.root / 'csv' / 'rtfm.csv').read_bytes(), first)


if __name__ == '__main__':
    unittest.main()
