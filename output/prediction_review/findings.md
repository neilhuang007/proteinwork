# What the three studies support

[Open the comparison charts](report.html) or [inspect the numerical results](report.json).

The review covers 1,602 saved test predictions. Each model was compared with the mean observed in its own training set. Lower error is better. The reported intervals resample whole clusters while keeping the trained models fixed. The results describe these data and cannot establish performance in a new experiment.

## Protein function

The chorismate mutase classifier had a Brier score of 0.176 across 199 test records. The baseline scored 0.250. The 95% interval for the reduction in error was 0.008 to 0.132.

For the 35 records marked as extrapolation, the model scored 0.273 against 0.249 for the baseline. Giving each similarity group equal weight changed the estimated gain from negative 0.024 to positive 0.021. The interval includes zero. Report the overall and extrapolation results separately. The data support a narrower claim about this benchmark than a claim about other protein families.

## Inhibition studies

For 974 records with a publication also represented in training, the CA2 model had an RMSE of 0.985 pKi against 1.142 for the baseline. For the 100 records from previously unseen publications, model error increased to 1.454 against 1.087 for the baseline.

The observed reversal deserves attention. The 100 records span 12 scaffold components and 11 publications. The 95% interval for gain was negative 1.023 to positive 0.594 when resampling scaffold components. A separate check resampling publications gave negative 0.984 to positive 0.637. Neither distinguishes a model advantage from a baseline advantage on that subset.

## Solubility

The ESOL model had an RMSE of 1.001 log units against 1.533 for the baseline. One scaffold group supplied 253 of 329 test records. The reduction in error was 0.532 with equal record weights and 0.508 with equal group weights. The direction survived this sensitivity check. Only one observation fell outside the model domain, so transfer outside that domain is unresolved.

## Reproducibility

The main analysis used 4,000 paired cluster draws with seed 42. A second run with 8,000 draws and seed 756 preserved the direction or uncertainty classification of every interval. All 18 reported model and baseline error values agreed with the corresponding scikit learn metrics within 0.000000000001. The publication sensitivity check used SciPy percentile resampling with 8,000 draws and seed 756.

From the repository root, run the following command to recreate the charts and JSON from the local saved prediction tables. Use a fresh destination each time.

```shell
python scripts/report_studies.py --output output/review_replay
```

The tables and this analysis stay in the local workspace. The reusable library and the synthetic example are on the research branch.

Run `python output/prediction_review/verify_results.py` with the local research environment to repeat the independent checks and publication analysis.
