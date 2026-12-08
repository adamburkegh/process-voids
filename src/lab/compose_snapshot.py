"""
Compose a published snapshot from its raw attempt directories.

A snapshot directory holds one `r<n>` directory per run that
contributed to it, plus a derived top level:

    results/<date>/
        r1/            one run's output, exactly as it wrote it
        r2/            another run's output
        csv/           composed from the attempts, headers normalised
        manifest.json  which attempt contributed which cells

The attempt directories are parallel partial attempts rather than
sequential versions - a sweep interrupted and resumed, or a later run
filling cells an earlier one did not reach - so they are named `r` and
not `v`, and none supersedes another.

Two rules make the layering worth having. The raw directories are never
edited: a result CSV keeps the column names the run emitted, including
an id that has since been superseded, because that is what the file
actually recorded. And nothing in the derived top level carries a
superseded name: `current_id` walks the registry's `superseded_by`
chain, so a reader of `csv/` sees the ids that are current at compose
time, with every rename listed in the manifest.

Where two attempts disagree about the same cell, composing stops. A
later-wins rule would publish one of two contradictory measurements
without saying so, and which one is right is not a question this module
can answer.
"""

import csv
import hashlib
import json
import logging
import shutil
from pathlib import Path

from lab.metric_registry import METRICS

logger = logging.getLogger(__name__)

ATTEMPT_GLOB = 'r[0-9]*'
ATTEMPT_NOTE = 'README.md'
COMPOSED_DIR = 'csv'
MANIFEST = 'manifest.json'

# A cell's identity. Two rows sharing these are the same measurement
# and must agree; rows differing in any of them are different cells.
KEY_FIELDS = ('log', 'combo', 'degradation_dim', 'degradation_level')

# Columns that are not metric ids, so the registry has nothing to say
# about them. Declared rather than inferred: a column that is neither a
# registry id nor named here is a column nobody has accounted for, and
# publishing it as though it were understood is how a mislabelled
# column reaches a reader.
ADMIN_COLUMNS = frozenset({
    # result rows
    'log', 'combo', 'degradation_dim', 'degradation_level',
    'dropped', 'dropped_count', 'status', 'elapsed_s', 'tree_source',
    'tree_cache_file', 'timed_out_count', 'timed_out_weight', 'node',
    # timings rows
    'metric_or_stage', 'seconds', 'rows',
    # run-history rows
    'log_id', 'source_csv', 'run_timestamp', 'combos', 'degradations',
    'levels', 'metrics', 'excluded_metrics', 'pythonhashseed',
    'process_voids_version', 'skipalignments_version', 'run_name',
    'out_csv', 'attempt',
})

TIMINGS_SUFFIX = '_timings.csv'
RUNS_CSV = 'runs.csv'

# An optional declaration in the snapshot root naming cells of a given
# attempt that must not reach the composed snapshot, each with the
# reason. It exists because an attempt is never edited: when a run
# turns out to have measured cells on the wrong input - a discovered
# tree re-rolled by a cold cache, say - the raw directory keeps what it
# measured, and the withdrawal records that the published snapshot does
# not use it, and why.
#
#   {"withdrawn": [{"attempts": ["r2", "r3"],
#                   "where": {"log": "rtfm", "combo": "inductive_noise20"},
#                   "reason": "..."}]}
#
# `where` matches on any subset of KEY_FIELDS. A withdrawal with no
# reason, or one that matches no row, stops the compose: the first is
# indistinguishable from dropping inconvenient data, and the second is
# a declaration that has stopped protecting anything while still
# looking as though it does.
#
# A withdrawal reaches results, not timings. Timings already carry one
# row per attempt that measured a cell rather than one row per cell -
# they are a log of work done, labelled by attempt - so the time a
# withdrawn measurement took is a fact about the attempt, and the
# manifest says which of its cells the snapshot does not use.
WITHDRAWN = 'withdrawn.json'

# Columns that describe the run rather than the result, so two
# attempts measuring one cell are allowed to differ on them. Wall-clock
# time is a property of the machine and its load; tree_source says
# whether this process discovered the tree or read it from cache, which
# is about the cache's state and not about the tree.
VOLATILE_COLUMNS = frozenset({'elapsed_s', 'tree_source'})

# How far two attempts' measurements of one cell may differ and still
# count as the same measurement, as a fraction of the value.
#
# Not a judgement that small differences do not matter. Aggregating
# metrics sum over a log's variants, and the summation order varies
# between processes, so two runs over the same cached tree can land on
# adjacent doubles. Composing 20261126 found exactly that: one cell's
# voidmass bounds differed by 1.1e-16 on a value of 0.147, about 7.5e-16
# relative, with voidsalign4, voidsat2 and voidmass_movecount2
# bit-identical across all 60 shared cells.
#
# 1e-12 sits three orders of magnitude above that noise and far below
# any precision this project reports or any difference a reader could
# act on. A value that moves by more than this moved for a reason, and
# the compose still stops. Every difference the tolerance absorbs is
# counted in the manifest, with the largest named, so the slack it
# actually used is visible rather than assumed.
AGREEMENT_REL_TOL = 1e-12

# A timings row's `metric_or_stage` names either a metric or a stage of
# the pipeline that feeds several metrics. Stages have no registry
# entry - they produce no column - so they are declared here, and a
# value that is neither stops the compose rather than being published
# as an id nobody defines.
PIPELINE_STAGES = frozenset({
    'dv',                     # skip-alignment derivation
    'classical',              # classical alignments
    'traces',                 # per-trace iteration
    'aligned_duration_cache',
    'executions_cache',
})


class ComposeError(Exception):
    """A snapshot that cannot be composed without a human decision."""


def _ebi_fingerprint():
    """
    The ebi build the metrics were computed against, identified by the
    digest of its executable.

    Not `ebi --version`: that string misreports the build, so recording
    it would put a false fact in the manifest. A digest cannot say which
    release this is, but it says exactly which bytes ran, and two
    snapshots agreeing on it used one build.

    The install path is deliberately not recorded - it is machine-local
    and this repo is public. Never raises: composing is a file
    operation and must not fail because a tool it only reports on is
    absent.
    """
    unknown = {'sha256': 'unknown', 'bytes': None}
    try:
        found = shutil.which('ebi')
        if not found:
            return unknown
        data = Path(found).read_bytes()
        return {'sha256': hashlib.sha256(data).hexdigest(), 'bytes': len(data)}
    except Exception:
        logger.warning('Could not fingerprint the ebi binary', exc_info=True)
        return unknown


def current_id(name):
    """
    The id `name` should be published under: itself if it is live or not
    a metric at all, or the end of its `superseded_by` chain.

    A retired id with no replacement keeps its own name. Renaming it
    would invent an id the registry does not define, and the registry is
    the dictionary for every result column ever written.
    """
    if name in ADMIN_COLUMNS or name in PIPELINE_STAGES:
        return name
    metric = METRICS.get(name)
    if metric is None:
        raise ComposeError(
            f'{name!r} is neither a registered metric id nor a declared '
            f'administrative column. Add it to lab.metric_registry, or to '
            f'ADMIN_COLUMNS if it is not a metric.')
    seen = [name]
    while metric.superseded_by:
        if metric.superseded_by in seen:
            raise ComposeError(f'superseded_by cycle through {seen}')
        seen.append(metric.superseded_by)
        metric = METRICS[metric.superseded_by]
    return seen[-1]


def normalise_columns(columns):
    """
    `columns` under their current ids, plus the renames that produced
    them.

    Two columns normalising to one id is an error: they would collide
    into a single column and one metric's values would vanish.
    """
    normalised = [current_id(column) for column in columns]
    duplicates = {c for c in normalised if normalised.count(c) > 1}
    if duplicates:
        raise ComposeError(
            f'columns collide after normalisation: {sorted(duplicates)}. The '
            f'attempt holds more than one id that resolves to the same '
            f'current id, so composing would drop values.')
    renames = {was: now for was, now in zip(columns, normalised) if was != now}
    return normalised, renames


def _read(path):
    with path.open(newline='', encoding='utf-8') as handle:
        reader = csv.reader(handle)
        rows = list(reader)
    if not rows:
        return [], []
    return rows[0], rows[1:]


def _write(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(rows)


def _attempt_dirs(root):
    attempts = sorted(d for d in root.glob(ATTEMPT_GLOB) if d.is_dir())
    if not attempts:
        raise ComposeError(
            f'{root} holds no attempt directories matching {ATTEMPT_GLOB!r}. A '
            f'snapshot is composed from its raw runs; there is nothing to '
            f'compose from.')
    for attempt in attempts:
        if not (attempt / ATTEMPT_NOTE).exists():
            raise ComposeError(
                f'{attempt.name} has no {ATTEMPT_NOTE} saying where it came '
                f'from. Every attempt records its own origin, so a reader '
                f'never has to reconstruct it from commit history.')
    return attempts


def _key(columns, row):
    lookup = dict(zip(columns, row))
    return tuple(lookup.get(field, '') for field in KEY_FIELDS)


def _relative_difference(one, other):
    """
    How far apart two cell values are as a fraction of their
    magnitude, or None when they are not both numbers.

    A CSV holds numbers as text and writers spell them differently: a
    pandas round-trip floats an integer count to `2.0` where `lab.run`
    wrote `2`. Comparing as numbers makes the spelling irrelevant.
    """
    if one == other:
        return 0.0
    try:
        x, y = float(one), float(other)
    except ValueError:
        return None
    if x == y:
        return 0.0
    scale = max(abs(x), abs(y))
    return abs(x - y) / scale if scale else abs(x - y)


def retired_without_replacement(name):
    """
    Whether `name` is a metric retired with nothing to normalise to.

    Such an id is not current at compose time, so the composed snapshot
    does not carry it. Keeping the column publishes it in whatever
    fraction of the grid the attempts predating the retirement happened
    to reach, under a name whose meaning may have changed since an
    earlier snapshot used it - present enough to look usable,
    inconsistent enough to mislead. `current_id` still answers with the
    id's own name: not renaming it and not publishing it are separate
    questions, and inventing a replacement id would be worse than
    either.
    """
    metric = METRICS.get(name)
    return bool(metric and metric.status == 'retired'
                and not metric.superseded_by)


def _read_withdrawals(root):
    """
    The snapshot's withdrawal declarations, validated.

    Returns a list of dicts carrying `attempts`, `where`, `reason` and
    a mutable `rows` count that composing fills in, so the manifest can
    report how far each one actually reached.
    """
    path = Path(root) / WITHDRAWN
    if not path.exists():
        return []
    document = json.loads(path.read_text(encoding='utf-8'))
    withdrawals = []
    for entry in document.get('withdrawn', []):
        reason = (entry.get('reason') or '').strip()
        if not reason:
            raise ComposeError(
                f'{path}: a withdrawal of {entry.get("attempts")} '
                f'{entry.get("where")} carries no reason. Withdrawing a '
                f'measurement without recording why is indistinguishable '
                f'from discarding it.')
        where = entry.get('where') or {}
        unknown = sorted(set(where) - set(KEY_FIELDS))
        if unknown:
            raise ComposeError(
                f'{path}: a withdrawal selects on {unknown}, which is not '
                f'part of a cell\'s identity {list(KEY_FIELDS)}.')
        withdrawals.append({
            'attempts': list(entry.get('attempts') or []),
            'where': where,
            'reason': reason,
            'rows': 0,
        })
    return withdrawals


def _withdrawn(withdrawals, attempt_name, record):
    """The withdrawal covering this row, if any, counting the hit."""
    for withdrawal in withdrawals:
        if withdrawal['attempts'] and attempt_name not in withdrawal['attempts']:
            continue
        if all(record.get(field) == value
               for field, value in withdrawal['where'].items()):
            withdrawal['rows'] += 1
            return withdrawal
    return None


def _note_tolerated(agreement, relative, column, key, attempts):
    """Record one difference the agreement tolerance let through."""
    agreement['tolerated'] += 1
    largest = agreement['largest']
    if largest is None or relative > largest['relative']:
        agreement['largest'] = {
            'relative': relative,
            'column': column,
            'cell': list(key),
            'attempts': attempts,
        }


def _compose_results(attempts, out_dir, manifest, agreement, withdrawals=(),
                     dropped=None):
    """
    Union the per-log result rows across attempts, keyed on the cell.

    Attempts may carry different metric rosters - a cheap-roster run
    filling cells an expensive one did not reach is the ordinary case -
    so columns are unioned and a cell a given attempt did not measure
    is left blank rather than being invented.

    A blank is not a measurement. A narrow-roster run emits the wide
    columns empty rather than omitting them, so blank carries exactly
    what a missing column carries - this attempt did not measure that -
    and an attempt holding a value fills another's blank.

    Disagreement about a shared cell stops the compose and names the
    columns that differ, since that is the fact a person needs in order
    to choose between two measurements. Two numbers count as the same
    measurement when they are within AGREEMENT_REL_TOL of each other,
    which absorbs summation-order noise and nothing wider; what it
    absorbs is counted in the manifest. Columns in VOLATILE_COLUMNS are
    exempt outright: they describe the machine or the cache, not the
    result.

    An attempt is credited with a cell - in the row's `attempt` column
    and in the manifest's count - when it introduced the cell or filled
    at least one of its blanks. A run that only repeats what another
    already measured contributed nothing and is not named.
    """
    by_log = {}
    for attempt in attempts:
        for path in sorted(attempt.glob('*.csv')):
            if path.name == RUNS_CSV or path.name.endswith(TIMINGS_SUFFIX):
                continue
            columns, rows = _read(path)
            normalised, renames = normalise_columns(columns)
            manifest[attempt.name]['renames'].update(renames)
            target = by_log.setdefault(path.name, {'columns': [], 'cells': {}})
            for column in normalised:
                if retired_without_replacement(column):
                    continue
                if column not in target['columns']:
                    target['columns'].append(column)
            for row in rows:
                record = {column: value
                          for column, value in zip(normalised, row)
                          if value != ''}
                if _withdrawn(withdrawals, attempt.name, record):
                    continue
                for column in sorted(record):
                    if retired_without_replacement(column):
                        entry = dropped.setdefault(
                            column, {'cells_with_a_value': 0,
                                     'reason': 'retired, no replacement'})
                        entry['cells_with_a_value'] += 1
                        del record[column]
                key = tuple(record.get(field, '') for field in KEY_FIELDS)
                held = target['cells'].get(key)
                if held is None:
                    target['cells'][key] = {'record': record,
                                            'attempts': [attempt.name]}
                    manifest[attempt.name]['cells'] += 1
                    continue
                differing = []
                for column in sorted(set(record) & set(held['record'])):
                    if column in VOLATILE_COLUMNS:
                        continue
                    relative = _relative_difference(
                        record[column], held['record'][column])
                    if relative is None or relative > AGREEMENT_REL_TOL:
                        differing.append(column)
                    elif relative:
                        _note_tolerated(
                            agreement, relative, column, key,
                            f'{held["attempts"][0]} vs {attempt.name}')
                if differing:
                    raise ComposeError(
                        f'{attempt.name} and {"+".join(held["attempts"])} disagree '
                        f'about cell {list(key)} in {path.name}, on {differing}. '
                        f'Two measurements of one cell cannot both be published; '
                        f'decide which attempt is right and remove or rename '
                        f'the other.')
                filled = [column for column in record
                          if column not in held['record']]
                if not filled:
                    continue
                for column in filled:
                    held['record'][column] = record[column]
                held['attempts'].append(attempt.name)
                manifest[attempt.name]['cells'] += 1
    for name, target in sorted(by_log.items()):
        columns = target['columns'] + ['attempt']
        rows = [[cell['record'].get(c, '') for c in target['columns']]
                + ['+'.join(cell['attempts'])]
                for _, cell in sorted(target['cells'].items())]
        _write(out_dir / name, columns, rows)
    return by_log


def _compose_timings(attempts, out_dir, manifest):
    """
    Timings name their metric in a `metric_or_stage` cell rather than a
    header, so normalisation reaches into the rows.
    """
    by_log = {}
    for attempt in attempts:
        for path in sorted(attempt.glob(f'*{TIMINGS_SUFFIX}')):
            columns, rows = _read(path)
            if 'metric_or_stage' not in columns:
                raise ComposeError(f'{path} has no metric_or_stage column')
            index = columns.index('metric_or_stage')
            renamed = []
            for row in rows:
                row = list(row)
                was = row[index]
                now = current_id(was)
                if was != now:
                    manifest[attempt.name]['renames'][was] = now
                row[index] = now
                renamed.append(row)
            target = by_log.setdefault(path.name, {'columns': columns, 'rows': []})
            target['rows'].extend(renamed)
    for name, target in sorted(by_log.items()):
        _write(out_dir / name, target['columns'], target['rows'])


def _compose_runs(attempts, out_dir, manifest):
    """
    One run-history row per attempt's run, with the attempt it describes
    named in the row, so provenance is readable without opening each
    attempt directory.
    """
    columns = None
    out_rows = []
    for attempt in attempts:
        path = attempt / RUNS_CSV
        if not path.exists():
            continue
        attempt_columns, rows = _read(path)
        if columns is None:
            columns = ['attempt'] + attempt_columns
        elif columns[1:] != attempt_columns:
            raise ComposeError(
                f'{attempt.name}/{RUNS_CSV} has different columns from an '
                f'earlier attempt: {sorted(set(attempt_columns) ^ set(columns[1:]))}')
        metrics_index = attempt_columns.index('metrics') if 'metrics' in attempt_columns else None
        for row in rows:
            row = list(row)
            if metrics_index is not None and row[metrics_index]:
                ids = []
                for was in row[metrics_index].split(';'):
                    now = current_id(was)
                    if was != now:
                        manifest[attempt.name]['renames'][was] = now
                    ids.append(now)
                row[metrics_index] = ';'.join(ids)
            out_rows.append([attempt.name] + row)
    if columns:
        _write(out_dir / RUNS_CSV, columns, out_rows)


def _log_ids():
    """
    Registered log id by the `log` value result rows carry.

    Result rows name a log by its XES stem; published files and plot
    commands name it by the id `lab.params` registers, and the two
    differ for the real-life logs (`BPIC2020_rfp` against
    `bpic2020_rfp`, `BPI_Challenge_2013_closed_problems` against
    `bpi2013_closed_problems`).
    """
    from lab.params import ALL_LOGS

    ids = {}
    for log_id, path in ALL_LOGS.items():
        # An externally-kept log is registered by filename and resolves
        # its directory only when used, so read the filename rather than
        # os.fspath: the mapping must not depend on configuration.
        name = Path(getattr(path, 'filename', None) or str(path)).name
        while Path(name).suffix in ('.gz', '.xes', '.xml'):
            name = Path(name).stem
        ids[name] = log_id
    return ids


def materialise_attempt(raw_csvs, attempt_dir, run_history_csv=None):
    """
    Turn one or more runs' output into the attempt directory
    `attempt_dir`.

    `lab.run` writes a single CSV covering every log of an invocation,
    plus a `_timings.csv` companion. An attempt directory holds one
    result and one timings file per log - the shape
    `lab.publish_results` writes and `compose` reads - so this splits by
    the `log` column, names each file by its registered log id, and
    leaves a note saying which runs produced it.

    Several CSVs make one attempt, because one logical attempt can be
    several invocations: the main grid and the claims fixture do not
    share a command line.

    The note records each run's output file by name only: the repo is
    public and a run's absolute path is machine-local.
    """
    import pandas as pd

    from lab.publish_results import publish, timings_path

    if isinstance(raw_csvs, (str, Path)):
        raw_csvs = [raw_csvs]
    raw_csvs = [Path(path) for path in raw_csvs]
    attempt_dir = Path(attempt_dir)
    for raw_csv in raw_csvs:
        companion = Path(timings_path(raw_csv))
        if not companion.exists():
            raise ComposeError(
                f'{raw_csv.name} has no {companion.name} companion. The '
                f'durations are part of what an attempt records.')
    if run_history_csv is None:
        run_history_csv = raw_csvs[0].parent / 'run_history.csv'

    ids = _log_ids()
    staging = attempt_dir / '_staging'
    staging.mkdir(parents=True, exist_ok=True)
    sources = {}
    cells = 0
    try:
        for index, raw_csv in enumerate(raw_csvs):
            rows = pd.read_csv(raw_csv)
            timings = pd.read_csv(timings_path(raw_csv))
            cells += len(rows)
            for log_value, group in rows.groupby('log', sort=True):
                log_id = ids.get(str(log_value), str(log_value))
                split = staging / f'{log_id}_{index}.csv'
                group.to_csv(split, index=False)
                timings[timings['log'] == log_value].to_csv(
                    timings_path(split), index=False)
                sources.setdefault(log_id, []).append(split)
        publish(sources, out_dir=attempt_dir, run_history_csv=run_history_csv)
    finally:
        for leftover in staging.glob('*'):
            leftover.unlink()
        staging.rmdir()

    history = pd.read_csv(run_history_csv) if Path(run_history_csv).exists() else None
    described = []
    for raw_csv in raw_csvs:
        stamp = ''
        if history is not None and 'out_csv' in history:
            names = history['out_csv'].map(lambda path: Path(str(path)).name)
            matches = history[names == raw_csv.name]
            if not matches.empty:
                stamp = str(matches.iloc[-1].get('run_timestamp', ''))
        described.append(f'- `{raw_csv.name}`' + (f', started {stamp}' if stamp else ''))

    (attempt_dir / ATTEMPT_NOTE).write_text('\n'.join([
        f'# {attempt_dir.name}',
        '',
        'Output of ' + ('one run' if len(raw_csvs) == 1 else f'{len(raw_csvs)} runs')
        + ' of `lab.run`:',
        '',
        *described,
        '',
        f'- logs: {", ".join(sorted(sources))}',
        f'- cells: {cells}',
        '',
        'Written by `lab.compose_snapshot --materialise`, split per log from',
        "each run's own output CSV. Column names are the runs' own; the",
        'composed `../csv/` carries the ids current at compose time.',
        '',
    ]), encoding='utf-8')
    return sorted(sources)


def compose(root):
    """
    Compose the snapshot at `root`, writing `csv/` and `manifest.json`.

    Raw attempt directories are read and never written. Composing is
    idempotent: the derived files are a function of the attempts, so
    recomposing after adding an attempt is the whole update procedure.
    """
    root = Path(root)
    attempts = _attempt_dirs(root)
    manifest = {
        attempt.name: {'renames': {}, 'cells': 0}
        for attempt in attempts
    }
    agreement = {
        'relative_tolerance': AGREEMENT_REL_TOL,
        'tolerated': 0,
        'largest': None,
    }
    withdrawals = _read_withdrawals(root)
    dropped = {}
    out_dir = root / COMPOSED_DIR
    by_log = _compose_results(attempts, out_dir, manifest, agreement,
                              withdrawals, dropped)
    _compose_timings(attempts, out_dir, manifest)
    _compose_runs(attempts, out_dir, manifest)

    for withdrawal in withdrawals:
        if not withdrawal['rows']:
            raise ComposeError(
                f'a withdrawal of {withdrawal["attempts"] or "any attempt"} '
                f'{withdrawal["where"]} matched no row. A declaration that '
                f'reaches nothing has stopped protecting anything while '
                f'still looking as though it does; correct or remove it.')

    document = {
        'snapshot': root.name,
        'composed_from': sorted(manifest),
        'cells': sum(len(t['cells']) for t in by_log.values()),
        'logs': sorted(Path(n).stem for n in by_log),
        'ebi_binary_at_compose': _ebi_fingerprint(),
        'agreement': agreement,
        'withdrawn': withdrawals,
        'dropped_columns': dropped,
        'attempts': manifest,
    }
    (root / MANIFEST).write_text(
        json.dumps(document, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    logger.info('Composed %s from %s: %d cells',
                root, ', '.join(sorted(manifest)), document['cells'])
    return document


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(
        description='Compose a published snapshot from its r<n> attempt directories.')
    parser.add_argument('snapshot', help='snapshot directory, e.g. results/20261126')
    parser.add_argument('--materialise', metavar='RAW_CSV', action='append',
                        default=None,
                        help="a lab.run output CSV to turn into an attempt "
                             'directory before composing; repeat it when one '
                             'attempt is several invocations; needs --attempt')
    parser.add_argument('--attempt', metavar='NAME', default=None,
                        help="the attempt directory to write, e.g. 'r2'")
    args = parser.parse_args(argv)

    if args.materialise and not args.attempt:
        parser.error('--materialise needs --attempt NAME')
    if args.attempt and not args.materialise:
        parser.error('--attempt is only meaningful with --materialise')
    if args.materialise:
        logs = materialise_attempt(
            args.materialise, Path(args.snapshot) / args.attempt)
        print(f'{args.attempt}: {", ".join(logs)}')

    document = compose(args.snapshot)
    print(json.dumps(document['attempts'], indent=2, sort_keys=True))
    print(f'{document["cells"]} cells from {", ".join(document["composed_from"])}')


if __name__ == '__main__':
    main()
