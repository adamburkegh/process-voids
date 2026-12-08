# Results snapshot: 2026-11-26

The cells `results/20260919` covers, re-measured after the
execution-grouping fix in `8710170` (v0.5.3, 26 November 2026). That fix
changed what `voidsalign` computes from the same alignments, so the
registry minted `voidsalign4` and retired `voidsalign3`; September's
figures for that metric, and for the `voidmass_*` family re-minted for
covermove, are computed under superseded ids.

Void metrics scored on a discovered process model while the event log it
is read against is progressively degraded. The subject is the shape of
the response across degradation levels, not any single cell's value.

## What a row is

One row per cell, keyed by `log`, `combo`, `degradation_dim` and
`degradation_level`, with every metric scored at the root of the model
`combo` discovered. Levels run 0.0 to 0.9; at full degradation the log
is empty and each metric falls through its own disagreeing no-data
default, so 1.0 is excluded. Per-node data is not published.

## The columns

`lab/metric_registry.py` is the dictionary: every metric column is an id
in it, carrying its definition, status and history. The void metrics are
three different readings of absence rather than one quantity and two
approximations of it, and none is this snapshot's headline:

- `voidsalign4` - the paper's \voidsalign, from skip-alignments' lumped
  normal form.
- `voidsat2` - the paper's \voidsat, from aligned elapsed time.
- `voidmass_process2_lower`/`_upper` - the paper's \voidmoveproc, from
  classical Petri-net alignment mass.

The rest are their inputs, tree-shape diagnostics, and bookkeeping.
`attempt` names the runs a cell's values came from, which `csv/runs.csv`
describes; a run is named where it supplied a value no earlier one had,
so the column credits contribution rather than listing every run that
measured the cell.

## Bounds, and when they are tight

Classical alignment search is given 100 seconds per trace variant
(`lab.params.CLASSICAL_ALIGNMENT_TIMEOUT`). A variant that exhausts it
is abandoned, and the metrics formed from alignment mass then report a
`_lower` and an `_upper` column rather than a single value.

These are bounds, not an interval estimate. `timed_out_count` and
`timed_out_weight` in the timings files say whether any variant was
abandoned in a cell; where none was, the two bounds coincide.

## Files

`csv/` holds one result file and one timings file per log, the timings
file carrying one row per metric per cell. `plots/` holds ten figures in
three panel arrangements.

The `rtfm` cells under `inductive_noise20` were re-measured on the tree
`results/20260919` used, after an earlier run discovered a different one.

## Regenerating the figures

```
python -m lab.cross_log_plots \
    --log bpi2013_closed_problems=results/20261126/csv/bpi2013_closed_problems.csv \
    --log rtfm=results/20261126/csv/rtfm.csv \
    --log bpic2020_rfp=results/20261126/csv/bpic2020_rfp.csv \
    --combos inductive_noise20 toothpaste_noise10 \
    --degradation-dims trace activity_frequency_gradual \
    --ylim 0 1 --panel-by metric --out-dir results/20261126/plots
```

`--panel-by log` produces the second arrangement, the one printed in the
paper. The third, `--panel-by log_metric`, additionally takes plain
`toothpaste` in `--combos`, since comparing reference models is its
point.

## Comparing with results/20260919

The same grid and the same discovered trees, so the two snapshots are
comparable cell by cell. What differs is confined to the metrics whose
ids were re-minted for a definition change in between. Every metric
whose definition did not change reproduces its September value.
