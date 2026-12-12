# Pinned CM acquisition

Run `python scripts/inspect_benchmark.py --fetch-only` from the repository root to
fetch the immutable upstream model without changing any tracked evidence. A network or pin failure leaves the existing cache untouched. Use `--download` instead to acquire a missing archive and regenerate the parameter inspection.
The archive and downloaded source snapshots stay under ignored `raw/`; the
parameter member is inspected directly inside the ZIP. No model training or
parameter transformation is performed.

Small manifests, coordinate metadata, explicit support, restriction proposals,
and score evidence are retained locally here. `configs/benchmark.json` identifies the
checkpoint. The admission decision and limitations are recorded in
`docs/week04/model_admission.json` and `docs/week04/benchmark_evidence.md`.
