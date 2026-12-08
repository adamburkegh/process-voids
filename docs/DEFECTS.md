# Defects

Bug tracker, including internal software engineering items that may have impact.

`DESIGN.md` carries open design questions.


## Issues with verified caller impact

None


## Internal software engineering work

* **Nested loops are untested in the execution grouping.** The grouping in
  `coveragemass._group_executions` composes a node's traversals from its
  children's, cut where the operator's language starts again. Loop nodes are
  covered at one level (`tests/process_voids/test_executions.py`), but no test
  in the repository builds a loop inside a loop, which is the case that
  exercises the cut rule.
* **`RUNNING_EXAMPLE_XES` names the wrong log.** `src/lab/fixtures.py:69`
  points at `data/payment_approval.xes`, the six-trace log of the other model,
  and the module docstring at :54 agrees with it. The running example is
  `payment_partial`. `build_payment_partial_tree` is correct, and eleven test
  modules repeat the error in prose.

