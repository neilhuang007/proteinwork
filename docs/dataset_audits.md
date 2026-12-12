# Auditing protein collections and saved runs

Use the same checks for a family alignment, a proteomics reference collection, a table of measured sequences, or a saved sampler trace. Choose a unit of comparison first. A complete chain, a domain and a peptide from that chain represent different records. The audit compares whole strings and makes no inference about biological equivalence.

## Installation

From a checkout with Python 3.13 or newer, run `python -m pip install .`. This installs Biopython and NumPy. The audit, verification, timing comparison and planner can run without a model download, an accelerator or the research stack.

Version 0.3 moves the sampler dependencies into the `research` extra. Use `python -m pip install ".[research]"` for those commands. For reproducing the full test environment, use the pinned Windows lock in the [research workflow](research_workflow.md). That lock also includes the independent adabmDCA test dependency. Changing the source changes the implementation fingerprint. Keep historical plans with the code that produced them.

## Reproduce an audit

The following example reads files already in the repository.

```python
from pathlib import Path
from proteinwork.audit import audit_datasets
from proteinwork.evidence import verify_run

run = Path("output/research/cm_exact_direct_final")
verification = verify_run(run)
report = audit_datasets({
    "trace": run / "trace.csv.gz",
    "export": run / "candidates.fasta",
})
assert verification["raw_observations"] == report["datasets"]["trace"]["records"]
print(report["overlaps"])
```

The raw trace has 2,048 observations of three distinct sequences. Its two exported sequences occur in 2,046 observations. The trace retains 2,045 observations beyond the first occurrence of each sequence. The selected FASTA loses this frequency information. Use the raw trace to study the sampler.

```shell
proteinwork verify output/research/cm_exact_direct_final
proteinwork audit trace=output/research/cm_exact_direct_final/trace.csv.gz export=output/research/cm_exact_direct_final/candidates.fasta
```

## Check a study split

For a CSV with a column called `split`, use `audit_splits("measurements.csv")`. To compare two independent data releases, supply each release as a named file. Choose the same sequence representation and scope for both.

```shell
proteinwork audit measurements.csv --group-by split --column sequence --fail-on-overlap
proteinwork audit previous=release1.faa current=release2.faa.gz --output overlap.json
```

An audit prints JSON. The optional output file must be new. Exit code 0 means the audit completed. Exit code 2 signals an input or execution error. With `--fail-on-overlap`, exit code 4 means at least one pair of groups shares an exact sequence. A grouped audit needs at least two nonempty groups. Use a small set of group labels such as cohort names or split names. The number of pair comparisons grows quadratically with the number of groups.

## What the report measures

* Inputs can be FASTA (`.fa`, `.faa`, `.fasta`, `.afa`) or CSV. Add `.gz` for gzip. Biopython parses FASTA records. CSV defaults to `aligned_sequence`, then `sequence`. Use `--column` to choose another field.
* Record identifiers do not participate in identity. Each row counts once, even with repeated identifiers. A candidate table with an occurrence column still counts each row once.
* Identity uses SHA256 of uppercase letters after removing `-` and `.` alignment gaps. Input must use the extended protein alphabet. Empty sequences and stop symbols cause an error. B, J, X and Z are counted as ambiguous and matched literally. For formats with significant lowercase characters, such as insertion annotations, first confirm that case folding is appropriate.
* The report includes byte hashes of files, group labels, record counts, repeats, ambiguity, gaps and ungapped length statistics. It omits sequence strings, individual sequence hashes and paths. Group labels are visible, so avoid sensitive identifiers.
* Each pair reports shared distinct sequences and the number of original records on each side with those identities. A shared sequence can appear in multiple pairs. Zero overlap cannot establish independence between related sequences, studies or training sources.
* The reader streams records and retains one digest count per distinct sequence in each group. File hashing reads the original bytes separately. No input file is rewritten.

## Interpret saved evidence

`verify_run` checks all required artifact hashes, trace dimensions and types, finite energies, chain and draw counts, checkpoint records and elapsed time. A successful result establishes internal consistency with the supplied manifest. It does not authenticate its author, rerun the model or prove convergence. Compare the manifest digest with an independently stored value when provenance matters.

The per chain adjacent repeat counts exclude the first draw and never compare across chains. They count identical consecutive endpoints. They cannot distinguish a rejection from another visit to the same state.

New archives store `warmup_states` separately in `trace.npz` with dimensions chain, warmup step and active position. Warmup contributes neither to raw observation counts nor to diagnostic estimates. Earlier archives can verify with `warmup_in_trace` false. A historical run cannot recover discarded states.

Timing eligibility also requires the first passing declared checkpoint, a passing diagnostic result and completion within budget. Reference runs and final endpoint measurements remain visible and ineligible. Verification and timing are separate from any claim about protein function.
