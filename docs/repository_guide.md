# Repository guide

## Start with a research question

* **Does the result depend on which study or family I look at?** Start with [prediction review](prediction_review.md). Use `proteinwork evaluate` for one table or `proteinwork review` for a list of comparisons. The [example folder](../examples/evaluation/) contains a synthetic CSV and a portable study list.
* **Are records shared across collections or splits?** See [dataset audits](dataset_audits.md). The `proteinwork audit` command checks exact matches. Related records can still appear in different splits.
* **Can I trust a saved run folder?** Use `proteinwork verify` on the [archived example](../output/research/cm_exact_direct_final/). This checks the saved evidence. Biological conclusions require separate evidence.

## Where the code lives

* [Command dispatch](../proteinwork/__main__.py) registers [review commands](../proteinwork/review_cli.py) alongside the original research commands.
* [Evaluation](../proteinwork/evaluation/) exposes the public Python interface. `manifest.py` validates the study list, `study.py` checks and groups table rows, `metrics.py` calculates paired errors and uncertainty, and `report.py` writes both offline formats. The earlier `proteinwork.evaluation_report` imports still work.
* [Audits](../proteinwork/audit.py) compare collections. [Shared validation](../proteinwork/validation.py) handles JSON configuration and file fingerprints.
* [Tests](../tests/) mirror those areas. Run `python -m unittest discover -s tests -p "test_evaluation.py"` after installing the library. The [workflow](../.github/workflows/tests.yml) checks an installed wheel outside the checkout and runs the broader suite in the research environment.

## How to read the archive

The [weekly reports](../reports/) record what was known at each milestone. [Research outputs](../output/research/) include evidence referenced by those reports. Keep those folders together so their relative links and checksums stay usable. Write new reviews into fresh directories. The [project README](../README.md) links the earlier research notes and milestones.
