# Aging Protein Network Analyzer

![Workflow: Map identifiers, then Retrieve edges, then Explore the graph](docs/workflow.svg)

An exploratory Python workflow for building and visualizing STRING protein-association networks around a panel of human aging-related genes.

## Quick start (offline example)

Python 3.12 is the CI target. From the repository root:

```bash
python -m venv .venv
# Activate the environment for your platform.
python -m pip install -r requirements.txt
python Analytical_Engine.py --input examples/synthetic_edges.csv --output-dir results/synthetic
python -m unittest discover -s tests -v
```

The example is intentionally fabricated (five edges, dummy protein labels, two edges passing the original thresholds). It checks the workflow, not any biological hypothesis. Output includes PNG and interactive HTML visualizations, the high-confidence edge CSV, and a score-ranking CSV. Add `--show` if you want to open plots interactively; the default writes output without opening windows.

## Workflow for your own data

1. [UniProt transformer.py](UniProt%20transformer.py) maps a list of UniProt accessions to STRING identifiers and writes `uniprot_to_ensp.csv`.
2. [Request  to the CVS.py](Request%20%20to%20the%20CVS.py) queries the human STRING network for the selected proteins at a confidence threshold of 900 on STRING's 0–1000 API scale and writes `protein_interactions.csv`.
3. Both retrieval scripts retain their original example panels. Use `--ids path/to/ids.txt` (one identifier per line) and `--output path/to/file.csv` to specify another panel and output. They require a network connection and query the version-pinned STRING 12.5 API. Record the retrieval date, panel, and filters in any scientific analysis. The mapping CSV contains an ENSP ID column: export its nonmissing values as one identifier per line for the second script. Live requests are not exercised by CI; the request parameters and response parsing are covered by mocked tests.
4. Run `python Analytical_Engine.py --input protein_interactions.csv --output-dir results/my_analysis`.

The input must contain `preferredName_A`, `preferredName_B`, `score`, `nscore`, `fscore`, `pscore`, `ascore`, `escore`, `dscore`, and `tscore`. The analysis expects normalized 0–1 scores, permits missing score cells, and excludes missing threshold scores from the high-confidence subset. Invalid score ranges and missing required columns are rejected. The original filter requires combined score ≥ 0.9, experimental score ≥ 0.8, and database score ≥ 0.7.

## Scope and limitations

STRING edges are functional associations and need not imply direct physical binding or a causal role in aging. Top counts reflect the supplied edge rows, not independently established biological importance. The sum of experimental and database scores is a ranking heuristic, not a probability or validated evidence metric. Results depend on the input panel, database version, and confidence filters.

Source: [STRING database](https://string-db.org/) ([API documentation](https://string-db.org/help/api/)). This is an exploratory prototype, not a validated clinical or predictive method.
