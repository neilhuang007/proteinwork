# Project reviews

## December 20 meeting materials

The [single page handout](../output/pdf/proteinwork_review_2026_12_20.pdf) shows the overlap in the archived comparison and separates pending measurements. The [code review](code_review_2026_12_20.md) records fixes, tests and verification limits. The [offline prediction review](../output/review_2026_12_20/report.html) and [numerical results](../output/review_2026_12_20/report.json) compare the saved prediction errors. Each analysis answers a different question.

The following commands use the local archive and the saved predictions. Choose a new output folder for each repeat.

```shell
python scripts/check_report_counts.py
python -m proteinwork review configs/prediction_review.json --output tmp/repeated_review
```

The [handout builder](../scripts/build_meeting_review.py) uses ReportLab and the Windows Georgia and Segoe UI fonts. The handout and count check also use the archived eight row review in `tmp/discovery-predictions/cm-library.csv`.

## Earlier records

The [October 18 biology submission review](biology_submission_review_2026-10-18.md) records the dataset checks and open questions. The [Week 4 review packet](../docs/week04/review_packet.md) outlines the benchmark decisions for discussion.

See the [project guide](../README.md) and [Week 5 implementation record](../docs/week05/README.md) for code, saved results and reproduction commands.
