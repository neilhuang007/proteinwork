# ProteinWork 0.5.0 code review

The review covers the [research branch](https://github.com/neilhuang007/proteinwork/tree/research-audit) from `5aec418` through `fa53d9c`, following the [earlier repository review](../tmp/code_review.md). The fixes are in [a6dc98b](https://github.com/neilhuang007/proteinwork/commit/a6dc98b1dcea1fa1e24efd2cd22b7a7e3d1ef8a5). The [prediction guide](../docs/prediction_review.md) and [audit guide](../docs/dataset_audits.md) define the behavior checked below. Unpublished inputs, model files and this report remain local.

## Standards

The first three findings involve documented requirements. The remaining two are design judgments.

1. **Checkpoint consistency.** The audit guide promises “internal consistency with the supplied manifest.” A checkpoint marked as passing could contain a false check and still qualify for a timing comparison. [Evidence validation](../proteinwork/evidence.py) now verifies each recorded status, compares the final checks with the diagnostics and permits a recorded budget failure after the last checkpoint. [The writer](../proteinwork/workflow.py) preserves a separate copy of the checks.
2. **Distinct names.** The prediction guide requires “exactly one distinct display name.” The HTML formatter displayed `team_a` and `team a` identically. [The renderer](../proteinwork/evaluation/report.py) preserves and escapes names, marks cohort rows and distinguishes them from the aggregate.
3. **Software versions.** The guide promises “software versions.” The offline page now shows the package and NumPy versions from the result alongside the input hash and column mapping.
4. **Duplicated code.** The audit and evaluation readers both checked file size, modification time and file identity before accepting a digest. Both now call [checked_digest](../proteinwork/validation.py).
5. **Scattered defaults.** Changing bootstrap settings required coordinating three copies. [The study module](../proteinwork/evaluation/study.py) now defines the defaults. The manifest uses them, and the command passes only explicitly supplied overrides.

## Spec

1. **Contradictory saved evidence.** The promised “internal consistency” failed in the other direction too. A failed final diagnostic could accompany a successful checkpoint and a claim of qualification. The [verification tests](../tests/test_evidence.py) cover this case, altered checkpoint checks with fresh hashes and a legitimate later budget failure.
2. **Ambiguous cohorts.** With the required “distinct display name” rule, a cohort named `All test records` must be easy to distinguish from the aggregate. [Rendering tests](../tests/test_evaluation.py) now cover that name and the underscore example.
3. **Corrupt compressed files.** The prediction guide says “the command identifies its position” and the audit guide promises exit code 2 for input errors. An invalid compressed block escaped both readers. Evaluation now reports the affected study. [The audit command](../tests/test_audit.py) returns the documented status.
4. **Offline provenance.** The prediction guide promises “column names, group counts, software versions and the source file hash.” The page now lists every mapped column, including the original cohort column even when the chart uses a descriptive heading. The JSON continues to preserve the source labels.

## Verification

* All 154 tests passed in the local checkout. All 34 focused tests passed against an installed wheel outside the checkout. The [GitHub jobs](https://github.com/neilhuang007/proteinwork/actions/runs/48986917431) passed on Linux and Windows.
* All 22 archived runs with checkpoint records passed verification. This verifies the saved evidence without repeating the original experiments.
* The [three study report](../output/review_2026_12_20/report.html) reproduced the earlier JSON on 1,602 test records. Only the package version changed. An independent check reproduced 18 metric values with scikit learn.
* The [historical recount](../scripts/check_report_counts.py) matched the published labels to all 44 distinct saved records. It did not regenerate the original lists. The separate set of 72 still has no measurements.

The standards review found five issues, led by contradictory checkpoint checks. The specification review found four, led by conflicting final outcomes. Both sets are resolved.