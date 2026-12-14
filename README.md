# Proteinwork

Compare saved model predictions across protein families, assays and studies. Audit collections for overlap and verify sampler evidence. The audit library works across protein families. The numerical sampling benchmark uses chorismate mutase.

## Quick start

Install from this checkout with Python 3.13 or newer. The example uses archived evidence and works offline after installation.

```shell
python -m pip install .
proteinwork review examples/evaluation/review.json --output study_review
proteinwork evaluate examples/evaluation/results.csv --task regression --cohort family --baseline previous --output review
proteinwork verify output/research/cm_exact_direct_final
proteinwork audit trace=output/research/cm_exact_direct_final/trace.csv.gz export=output/research/cm_exact_direct_final/candidates.fasta
```

Open `study_review/report.html` to compare two baselines on the same saved predictions. For a single comparison, open `review/report.html` to see how the result varies by family. The [prediction review guide](docs/prediction_review.md) explains how to compare your own predictions, resample whole groups and interpret uncertainty. The example table is synthetic.

The example trace contains 2,048 observations and three distinct sequences. The two exported sequences account for 2,046 of those observations. Use the trace for frequency estimates and the export for a list of distinct records.

For a table containing study splits, run `proteinwork audit measurements.csv --group-by split --fail-on-overlap`. Python users can import `audit_datasets` and `audit_splits` from `proteinwork.audit`. See the [dataset audit guide](docs/dataset_audits.md) for input formats, examples and limits.

The [repository guide](docs/repository_guide.md) maps each task to its command, Python module, tests and examples.

**Installation options.** The default install needs only NumPy and Biopython. For the numerical research commands use `python -m pip install ".[research]"` or the full Windows environment described below.

## Protein and small-molecule discovery models

The repository ships **three fitted, offline screening models**. Choose the endpoint that matches the decision: compare selection rules for aligned chorismate-mutase (CM) sequences, inspect exploratory scores for human carbonic anhydrase II (CA2) inhibition, or estimate aqueous solubility. The models score supplied inputs; they do not infer binding for arbitrary drug–protein pairs.

| Model | Measured endpoint | Train / held out | Held-out result | Constant baseline |
| --- | --- | ---: | --- | --- |
| [`cm-function`](models/cm-function/report.json) | Binary growth complementation, published P1 CM designs | 804 / 199 sequences | AUROC **0.825**; average precision **0.755** | 0.500; 0.472 |
| [`ca2-pki`](models/ca2-pki/report.json) | Human CA2 inhibition, pKi | 4,456 / 1,074 compounds | RMSE **1.038** pKi; MAE **0.800** | RMSE 1.137 pKi |
| [`esol`](models/esol/report.json) | Measured aqueous solubility, log₁₀(mol/L) | 788 / 329 compounds | RMSE **1.001** log units; MAE **0.766** | RMSE 1.533 log units |

All three shipped models retain their training-fold weights. Their held-out examples were not used to fit descriptors, choose hyperparameters or refit a deployment model. Each model directory contains `model.json.gz` (portable fitted coefficients and training-domain references, no pickle), `split.csv.gz` (complete row-level split and held-out predictions), and `report.json` (source, method, baseline and limitations). Reloading in fresh processes reproduced all 1,602 held-out scores to within 2 × 10⁻¹⁵.

## Does CM screening buy more hits?

**Do not use the classifier as the default selector for a 24-assay design batch.** Its ranking enriches for functional proteins versus random sampling, but the relevant comparison for a lab is against a cheap sequence-similarity rule. We wrote the [decision protocol](configs/cm_decision_study.json) before computing these hit counts, kept the model weights unchanged, and ran it on actual published complementation labels. For the primary cohort we required at least three additional hits over the neighbor policy *and* more hits than the 95th percentile of uniform random draws.

| Measured cohort | Eligible distinct representatives | Classifier hits / 24 | Neighbor hits / 24 | One random draw / 24 | Random expected hits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Held-out P1 designs (primary) | 82 | **16** | 14 | 12 | 9.07 |
| Natural homologs (transfer) | 524 | **16** | 9 | 10 | 9.11 |

The three policies selected from the **same** pool: inputs had to be in-domain, below 80% identity to training, and represented once per 80%-identity connected group. The nearest-neighbor rule compares similarity to the closest positive versus closest negative **training** sequence. Random expectation is exact for the finite pool, without replacement. On P1 the model cleared the random upper threshold (12 hits), but it and the neighbor policy picked 17 of the same proteins. Of the seven unique picks on each side, five model picks and three neighbor picks were functional: a **two-hit gain**, below the fixed three-hit hurdle. The seven-hit gain on natural homologs is worth investigating separately; those labels came from the same published assay, and natural sequences contributed to the upstream generator that produced the P1 designs. The secondary result does not reverse the primary decision. See the [full results](output/cm_decision_v1/summary.json) and [paired counts](output/cm_decision_v1/p1_holdout/readout.json).

**For a collaborator with an assay:** use this as a comparison workflow, not a claim that new designs work. The [unmeasured panel](output/cm_decision_v1/unmeasured_panel_receipt.json) started from 2,001 published generated sequences, leaving 890 eligible distinct representatives. Here the three lists of 24 did not overlap: a full comparison needs **72 unique binary outcomes**, not 24. [None have been measured](output/cm_decision_v1/unmeasured_panel_status.json). If a lab already plans to collect compatible measurements, it can freeze a fresh panel privately; we would not fund the model-first strategy on the historical result alone.

```powershell
# From the project root, using the research/discovery environment defined below.
$py = './.venv-pilots/Scripts/python.exe'
& $py scripts/inspect_benchmark.py --fetch-only  # only if the CM archive is absent
& $py -m proteinwork cm-study backtest --output output/my_cm_decision
& $py -m proteinwork cm-study plan --published --output tmp/my_private_panel --assay-id $assayId --positive-rule $approvedBinaryCallingRule
& $py -m proteinwork cm-study readout --panel tmp/my_private_panel --measurements tmp/my_private_panel/worksheet.csv
```

Set `$assayId` and `$approvedBinaryCallingRule` to the agreed assay identifier and binary calling rule **before** collecting outcomes. Replace `--published` with `--input your_aligned_CM.faa` for a genuinely unmeasured local collection. The coordinator keeps `coordinator_key.csv` private; the assessor receives only `assessor.json` (the rule) and `worksheet.csv` (randomized opaque identifiers). Measure an overlapping specimen once. Return `1` or `0` only for observed calls under that rule. Blank or absent calls produce `pending_measurements`, with no hit-rate comparison. Replanning reproduces the policy choices but deliberately creates new blind IDs; always read results against their original panel.

## Score your inputs

From the repository root, on the supported Windows x86-64 environment:

```powershell
uv venv .venv-pilots --python 3.13.5   # fresh checkout only
uv pip sync requirements/discovery-win-py313.txt --python .venv-pilots/Scripts/python.exe --require-hashes --link-mode=copy
uv pip install --python .venv-pilots/Scripts/python.exe -e . --no-deps --link-mode=copy
$py = './.venv-pilots/Scripts/python.exe'
& $py -m proteinwork predict --model models/esol --value 'CCO'
& $py -m proteinwork predict --model models/ca2-pki --input compounds.csv --output ca2-scores.csv
$example = (Get-Content models/cm-function/report.json -Raw | ConvertFrom-Json).example_input
& $py -m proteinwork predict --model models/cm-function --value $example.aligned_sequence
```

`compounds.csv` needs `id,smiles`. Protein batches accept an aligned FASTA or CSV with `id,aligned_sequence` (`candidate_id` also works). Supply the original 96 P1 alignment columns including gaps; do not pad an unaligned sequence. Output preserves input order. When ranking is enabled, `rank=1` is the highest score among **in-domain** records. CM and CA2 return scores without automatic batch ranks after their decision and transfer evaluations. Use `--exploratory-rank` for explicit exploratory ordering only. The frozen bundles retain their original training assessments; the CLI and Python prediction interface also apply this later deployment guidance. Out-of-domain estimates are marked and not ranked; invalid inputs receive no score. Existing outputs are never overwritten. For repeated scoring in Python, `from proteinwork.discovery import load_predictor` and call `score = load_predictor('models/ca2-pki')`, then `score(smiles)`.

**Interpreting the endpoints.** The CM classifier holds out entire connected groups at 80% aligned identity (shared gaps do not count as matches). Its score estimates a complementation label, not catalytic rate. On the 2,001 published lambda-one generated sequences, all distinct from P1, 1,326 were inside its original training-domain rule. The stricter decision study additionally removes near-training sequences and keeps one representative per similarity group. These are predictions, not new assay results. The eight sequences in the repository's exploratory Q5SLA5 library all have a gap pattern absent from P1 training; the classifier correctly left them unranked.

For chemistry, canonical isomeric structures are deduplicated before splitting. Compounds sharing an achiral Bemis–Murcko scaffold are kept together; acyclic compounds form one group. The CA2 split also links scaffolds that share an identical chiral Morgan fingerprint, including transitive links, so no held-out molecule has a feature vector seen in training. Three originally nominated holdout scaffolds moved to training under this rule. The ESOL model uses seven structure-derived descriptors. Larger pKi means stronger predicted inhibition, while larger log solubility means higher predicted solubility. One log unit corresponds to a factor of ten, so do not interpret small predicted differences as precise potency or solubility differences. CA2 pools multiple published assay conditions, and ESOL does not predict solubility at a user-specified pH. Neither endpoint measures selectivity, exposure, efficacy or safety.

**CA2 study transfer is the limiting result.** Of 1,074 held-out compounds, 974 still shared a source publication with training and 973 shared an assay. Across the full holdout, predicted and measured pKi had Spearman rank correlation **0.472**. On the 100 compounds from 11 previously unseen publications and 12 unseen scaffolds, with neither a shared assay nor an identical training fingerprint, correlation fell to **−0.049** and RMSE rose to **1.454**, worse than the training-mean baseline (**1.087**). This is a retrospective subgroup, not a prospective trial. Use the CA2 output to formulate hypotheses, not to order experiments in a new assay without independent calibration. The ESOL scaffold-holdout rank correlation was **0.814**.

## Reproduce training

```powershell
foreach ($task in 'cm-function','ca2-pki','esol') {
    & $py -m proteinwork train --task $task --fetch --output "output/retrained/$task"
}
```

Training verifies the pinned input bytes. `--fetch` permits downloading a missing P1 or ESOL dataset; omit it for offline training from cache. The CA2 snapshot is included in `data/discovery/ca2_ki_chembl37.csv`. It contains 6,118 exact positive Ki measurements in nM from 489 direct, confidence-9 binding assays (453 publications), filtered for single-protein format and no annotated variant. The fit aggregates repeat measurements by median pKi after the conversion `pKi = 9 − log₁₀(Ki in nM)`. Compound and assay identifiers remain available in the source table. To rebuild the extract while the live API serves release 37, use `python scripts/fetch_ca2.py --output NEW_FILE.csv`.

**Sources:** CM labels are from [Russ et al.](https://doi.org/10.1126/science.aba3304), distributed by [Calvanese et al.](https://doi.org/10.1093/nar/gkaf832). No feedback-informed Potts energy is used to train the classifier. CA2 measurements and the derived table are from [EMBL-EBI ChEMBL 37, target CHEMBL205](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL205), licensed under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). Solubilities are from [Delaney](https://doi.org/10.1021/ci034243x) via [MoleculeNet](https://doi.org/10.1039/C7SC02664A); the distributed ESOL prediction column is never a feature or a label.

## Numerical sampler benchmark

**Ready for use as a numerical sampler benchmark.** On a freshly downloaded chorismate-mutase (CM) checkpoint, direct Gibbs and corrected THRML sampling both passed the preset accuracy criteria on the development and evaluation cases. Each case varies two sites on the full 96-column model background, so all four sequence probabilities can be calculated, rather than estimated by another sampler.

| Four-state case | Direct: observations / TV error | Corrected THRML: observations / TV error |
| --- | ---: | ---: |
| Development | 2,048 / 0.000528 | 2,048 / 0.000940 |
| Evaluation | 2,048 / 0.009078 | 8,192 / 0.013983 |

The [run results](output/cm_readiness.json) record the weights, methods, seeds, thresholds checked, structure snapshots and 120 passing regression tests. Observations are totals across four chains at the first passing checkpoint. Total variation (TV) is half the sum of absolute differences between observed and exact state probabilities; the preset maximum is 0.02. The evaluation used the same method settings as development and separate seeds. These runs measure sampling accuracy, not enzyme activity or a hardware speedup.

**Why the comparison matters.** The new `kernel` command separates having the right equilibrium from getting there quickly. On the development case both mathematical kernels preserved the full-source target to about 1.1 × 10⁻¹⁶, but after one observation the worst starting state's TV distance from equilibrium was 0.000446 for direct Gibbs and 0.421 for corrected encoded sampling. This is a property of the transition probabilities, not the TV error of a sampled trace. As [He et al.](https://arxiv.org/abs/1606.03432) discuss, a systematic Gibbs sweep preserves its target without generally satisfying detailed balance.

**Where the evidence stops.** The weights come from the feedback-informed family model of [Calvanese et al.](https://doi.org/10.1093/nar/gkaf832) ([data deposit](https://doi.org/10.5281/zenodo.15115193)), building on the CM experiments of [Russ et al.](https://doi.org/10.1126/science.aba3304). Prior assay labels informed training; neither a model score nor a match to a native structure is an independent activity measurement. Reanalyzing the [131,072-observation broad trace](docs/week08/README.md) reproduced its diagnostics exactly: 121 frequency uncertainties exceed the limit and 11 are unknown. A fresh 8,192-observation broad run completed candidate selection and export under its explicit exploratory setting. The broad library remains exploratory.

The project now includes a working computational workflow for chorismate mutase candidate libraries: validated model loading, exact residue restrictions, optimized direct sampling, corrected encoded sampling through THRML, diagnostics, constrained candidate selection, FASTA export and an assay data round trip. Physical Extropic device access is not configured. No new biological measurements or improved protein function are claimed.

Read the [research workflow and engineering decisions](docs/research_workflow.md) for the complete input and output contract, applied rules, optimization choices, limits and commands. The [encoded method](docs/encoded_method.md) states the sampler correction and its tests. The [Extropic review](docs/research/extropic_engineering_2026_10_23.md) explains the hardware boundary and reusable libraries.

## Reproduce the numerical benchmark

From a Windows x86-64 checkout, create the environment if necessary, fetch the published weights without rewriting the committed evidence, then run the two samplers. Use new output directories each time:

```powershell
uv venv .venv-pilots --python 3.13.5   # fresh checkout only
uv pip sync requirements/research-win-py313.txt --python .venv-pilots/Scripts/python.exe --require-hashes --link-mode=copy
uv pip install --python .venv-pilots/Scripts/python.exe -e . --no-deps --link-mode=copy
$py = './.venv-pilots/Scripts/python.exe'
& $py scripts/inspect_benchmark.py --fetch-only
foreach ($method in 'direct','thrml') {
    & $py -m proteinwork kernel --request "configs/cm_exact_$method.json"
    & $py -m proteinwork run --request "configs/cm_exact_$method.json" --output "output/my_cm_$method"
    & $py -m proteinwork verify "output/my_cm_$method"
}
```

After acquisition, these runs work offline. To run the planner evaluation, freeze the fresh development runs with `& $py -m proteinwork freeze-plan --runs output/my_cm_direct output/my_cm_thrml --output output/research/frozen_plan_v2.json`, the path expected by `configs/cm_eval_planner.json`. Historical plans belong to the implementation and runtime that produced them; preflight now rejects incompatible plans before sampling. The full library request explores the broad CM model, then runs actual THRML batch optimization against a greedy incumbent. `configs/cm_library.json` selects with SciPy MILP. The exact direct and THRML requests validate both sequence sampling paths against known probabilities. The library requests explicitly allow exploratory exports because the broad target has no independently qualified reference yet.

Every run produces raw traces, sampling diagnostics, applied rules, a timing profile, candidate CSV, aligned and ungapped FASTA, an assay worksheet and a hashed manifest. Existing output directories are preserved. Use `python -m proteinwork --help` for validation, execution, verification, comparison, frozen planning and measurement ingestion.

## Check the structural reference

The [UniProt Q5SLA5](https://www.uniprot.org/uniprotkb/Q5SLA5/entry) accession has 355 residues; the alignment maps to residues 2–90. We downloaded both experimental crystal forms, [2D8D](https://www.rcsb.org/structure/2D8D) and [2D8E](https://www.rcsb.org/structure/2D8E). Their deposited 90-residue sequences match the accession prefix exactly. Within the 89 mapped positions, 2D8D has C-alpha coordinates for **80** in chain A and **83** in chain B; 2D8E has **88** in chain A. Residue 2 is unresolved in all three chains. The legacy PDB files cross-reference Q72LN8, so the reported mapping to Q5SLA5 is explicitly based on sequence identity, not that accession label. These structures check native coordinates and do not enter the sampler.

```powershell
foreach ($entry in '2D8D','2D8E') {
    curl.exe --fail --location "https://files.rcsb.org/download/$entry.pdb" --output "data/benchmark/raw/$entry.pdb"
    & $py scripts/inspect_benchmark.py --structure "data/benchmark/raw/$entry.pdb"
}
```

## Historical preparation through Week 4

The material below records the original preparation and milestone plan. Statements about future production implementation describe that earlier stage. The current implementation and its evidence are documented above; historical biological review and assay limitations remain in effect.

The current project uses an existing trained protein model and Extropic's THRML tools to generate candidate sequences. We compare a direct sampler with a corrected encoded method, measuring the total time needed to reach the same sampling accuracy.

Start with the [shared project plan](docs/project_plan.md), then use the [biology lead guide](docs/biology_lead_guide.md) and [computer lead guide](docs/computer_lead_guide.md) for the individual assignments. The sections below record the existing technical preparation and runnable exercises.

Reproducible technical preparation through **Week 4** of the revised 18-week plan. The project compares direct and corrected encoded protein sampling, with a small planner choosing methods by measured cost while preserving a fixed target distribution.

Weeks 1–3 technical deliverables are complete. Week 4 has a concrete model, coordinate map, restriction cases, accuracy proposal and updated plan. **Both-lead agreement and adviser review remain pending.** The production loader, project samplers and planner remain later milestones.

## Technical deliverables

See the [project reviews](reports/README.md) for meeting materials and code review notes.

| Week | Technical evidence |
| --- | --- |
| 1 | [Scope](docs/week01/scope_draft.md), [three-family comparison](docs/week01/candidate_families.md), [model-reading exercise](docs/week01/model_reading.md) |
| 2 | [Setup and runs](docs/week02/README.md), [biology pilot](docs/week02/biology_pilot_log.md), [systems pilot](docs/week02/systems_pilot_log.md) |
| 3 | [Gibbsiq audit and related work](docs/week03/research_audit.md), [learning results](examples/week03/output/learning_checks.json), [upstream reuse check](examples/week03/output/upstream_reuse.json) |
| 4 | [Earlier project plan](docs/archive/project_plan_sampling_2026_10_21.md), [benchmark contract](docs/week04/benchmark_contract.md), [admission evidence](docs/week04/benchmark_evidence.md), [review packet](docs/week04/review_packet.md) |
| 5 | [Shared biology and computing exercise](docs/week05/README.md), [residue analysis and candidate annotations](examples/week05/output/summary.json), [fresh direct sampling run](output/week05/cm_direct/manifest.json) |

## Setup and run

The existing `.venv-pilots` environment has Python 3.13.5 and official adabmDCA 1.0.0 / thrml 0.1.4. On a fresh Windows x86-64 checkout, install the exact hashed lock with `uv`:

```powershell
uv venv .venv-pilots --python 3.13.5
uv pip sync requirements/pilots-win-py313.txt --python .venv-pilots/Scripts/python.exe --require-hashes --link-mode=copy
uv pip check --python .venv-pilots/Scripts/python.exe
```

From this directory, run the milestones:

```powershell
& ./.venv-pilots/Scripts/python.exe examples/week01/model_reading.py
& ./.venv-pilots/Scripts/python.exe examples/week02/adabmdca_pilot.py
& ./.venv-pilots/Scripts/python.exe examples/week02/thrml_pilot.py
& ./.venv-pilots/Scripts/python.exe examples/week03/learning_checks.py
& ./.venv-pilots/Scripts/python.exe examples/week03/upstream_reuse_check.py --source E:/projects/Gibbsiq
& ./.venv-pilots/Scripts/python.exe scripts/inspect_benchmark.py --download
& ./.venv-pilots/Scripts/python.exe -m unittest discover -s tests -v
```

The reuse exercise requires the trusted Gibbsiq checkout at the audited commit recorded in its script and the audit note. It verifies the remote, commit, clean tree and license before importing; it leaves that project unchanged. The main project tests do not require this external checkout.

Package installation and the first model download need network access. The pinned CM ZIP is cached under ignored `data/benchmark/raw/`; subsequent inspection is offline. Saved small artifacts allow the project tests to run without downloading the archive. Run scripts overwrite their own result files; timings and observation timestamps can differ. The setup lock targets Windows/Python 3.13; resolve and record a separate lock for another platform.

Weeks 1 and 3 learning exercises, and the Week 4 inspector, use only the standard library and can also run with the original `.venv/Scripts/python.exe`. The full test suite needs `.venv-pilots` because it checks the installed adabmDCA API.

## Verified results

- Week 1: all nine exact-state arithmetic checks passed.
- Week 2: official adabmDCA returned 2,048 sequences and matched nine reference energies; thrml returned all 4,096 requested observations. Their descriptive total variation errors are 0.015731 and 0.002280, respectively. Different sample layouts make these unsuitable as a performance comparison.
- Week 3: 69 focused upstream Gibbsiq tests passed. All nine synthetic energies matched across original, categorical, QUBO and Ising representations. Small transition examples verify the required proposal ratio and rejection retention.
- Week 4: complete model key coverage, exact forbidden-state support, biological coordinates, full-model score arithmetic and four nonempty restriction cases are verified.

[validation_summary.json](docs/validation_summary.json) records the integrated project tests and artifact checks. Per-week logs and source fingerprints remain alongside their artifacts. Upstream TorchScript deprecation warnings are retained in the Week 2 records.

## Proposed benchmark and next work

[benchmark.json](configs/benchmark.json) pins the feedback-informed CM checkpoint. The [96-column position map](data/benchmark/position_map.csv) links an unmodified anchor to Q5SLA5 residues 2–90. That anchor is outside the model's support; a separately labelled computational witness supplies valid restricted states. The original 362 negative-infinity fields are preserved as zero-probability choices.

[restriction_cases.json](data/benchmark/restriction_cases.json) separates development and evaluation inputs. [evaluation.json](configs/evaluation.json) proposes accuracy targets, four-chain comparisons, equal budgets and end-to-end timing. These are specified future experiments, not achieved sampling or speedup results. No independent biological assay holdout is claimed.

Complete the [human review record](docs/week04/review_packet.md), then Week 5 implements the support-aware production loader, restriction checks and JAX exercises. The original plan's remaining milestones and contingency rules are retained in the updated project plan.
