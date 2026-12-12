# Does a model generalize?

Proteinwork compares predictions already made on a test set with a baseline. It reports the overall result, the result in each cohort and how much the answer depends on the largest clusters. No model weights or sequence inputs are required.

## Run the example

From a checkout, install with `python -m pip install .` using Python 3.13 or newer. The small [example](../examples/evaluation/results.csv) uses invented numbers and two fictional families.

```shell
proteinwork evaluate examples/evaluation/results.csv --task regression --cohort family --baseline previous --output review
```

Open `review/report.html` in a browser. It works offline. The same numbers and input hash are in `review/report.json`. Choose a fresh output folder each time.

In the example, the new model has an RMSE of 0.467 and the previous model has an RMSE of 0.397. The new model does better in North and worse in South. The pooled point estimate favors the previous model. The interval includes zero, so the observed advantage is uncertain.

## Repeat a review across studies

Save your study definitions in one JSON file. The [example review](../examples/evaluation/review.json) uses the same synthetic table twice to show how the comparison changes when the baseline changes.

```shell
proteinwork review examples/evaluation/review.json --output study_review
```

From Python, use the same file and inspect the results before writing the report.

```python
from proteinwork.evaluation import evaluate_studies, write_report

studies = evaluate_studies("examples/evaluation/review.json")
for study in studies:
    print(study["title"], study["metric"], study["overall"]["gain"])
write_report(studies, "python_review")
```

Set `schema_version` to 1 and provide a nonempty `studies` list in display order. Optional `draws` and `seed` apply to every study. Each entry needs a unique `title`, a `table` path relative to the JSON file or an absolute path, and a `task` of `binary` or `regression`. You can mix task types. Every study keeps its own units, baseline, test population and uncertainty interval. Do not pool their gains.

* Use `columns` to map any of `identifier`, `split`, `cluster`, `observed`, `predicted`, `baseline` and `cohort` to CSV headers. Omitted fields use the defaults below.
* To make technical labels readable, supply a `cluster_title` and, if using a cohort, a `cohort_title`. Optional `labels` must give each observed test cohort exactly one distinct display name. The JSON keeps its original value in `source_label`.
* To repeat a published analysis, copy each study's `file_sha256` from the report into its `sha256` field in the study list. This checks the exact input bytes, including compression. If any study fails, the command identifies its position and leaves no partial report.

## Use your own table

Provide a UTF8 CSV, optionally compressed with gzip. Each row represents one distinct record. Both training and test rows are required. Put a single outcome with consistent units and conditions in each study. The file can contain additional columns.

* `id` must be unique and nonempty. Use `--identifier` for a different column name.
* `split` contains `train` or `test`. Use `--split` for a different name.
* `group` identifies the unit that must stay together during resampling. Set `--cluster` to the relevant column, such as a study identifier or an existing similarity group. The same cluster cannot appear in both splits.
* `value` is the measured outcome. Set `--observed` to override. For `--task binary`, supply 0 or 1.
* `prediction` holds a finite test prediction. Use `--predicted` to override. Binary tasks require probabilities between zero and one. Training predictions are ignored.
* `--baseline` names a second prediction column on the same test rows. If omitted, the comparator is the mean training outcome, which is the observed training prevalence for binary tasks.
* `--cohort` names a test subset column such as family, assay type, publication history or collection date band. These labels appear in both reports. Blank test labels or predictions stop the evaluation.

Do not use a record identifier as the cluster unless records are independent. The software validates the supplied identifiers. It cannot establish that model fitting was independent of test data or that related records received the same identifier. Provenance and the chosen grouping still need review.

## Python interface

```python
from proteinwork.evaluation import Columns, evaluate_predictions, write_report

study = evaluate_predictions(
    "examples/evaluation/results.csv",
    task="regression",
    title="Two example families",
    columns=Columns(cohort="family", baseline="previous"),
    draws=4000,
    seed=42,
)
print(study["overall"])
write_report([study], "family_review")
```

Pass several study dictionaries to `write_report` to view different endpoints together. Each chart has its own scale. The report omits individual identifiers and predictions but includes the title, cohort labels, column names, group counts, software versions and the source file hash. The JSON stores the random seed and draw count.

## How to read the results

1. **Choose the metric.** Regression uses the square root of mean squared error (RMSE). Binary evaluation uses mean squared error of the predicted probabilities (Brier score). Both reward lower error.
2. **Compare the same observations.** Gain is baseline error minus model error. Positive gain favors the model. Different outcomes or units can have different gain scales.
3. **Inspect dependence.** The default estimate gives every test row equal weight. The sensitivity estimate gives each cluster equal weight by averaging squared errors within clusters first. For RMSE the square root is applied after averaging. A sign reversal means the conclusion depends on whose errors count most.
4. **Read the interval.** The paired bootstrap samples as many clusters as there are in that subset, with replacement. It keeps each cluster intact and uses the same draw for both predictions. The interval contains the central 95% of the resulting gains. A single cluster has no interval. The defaults are 4,000 replicates and seed 42. Use `--draws` or `--seed` to change them.
5. **Limit the claim.** Results condition on a fixed training set and fitted model. They assume exchangeable independent clusters. Subsets may share clusters and small samples can give unstable intervals. A change in direction between cohorts is descriptive. It does not by itself establish a difference between populations.

The evaluation sampler operates on recorded prediction errors. The existing numerical sequence benchmark still uses the chorismate mutase contract.
