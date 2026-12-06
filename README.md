# Aging Protein Network Analyzer

![Workflow: Map identifiers, then Retrieve edges, then Explore the graph](docs/workflow.svg)

An exploratory Python workflow for building and visualizing STRING protein-association networks around a panel of human aging-related genes.

## Workflow

1. [UniProt transformer.py](UniProt%20transformer.py) maps a list of UniProt accessions to STRING identifiers and writes `uniprot_to_ensp.csv`.
2. [Request  to the CVS.py](Request%20%20to%20the%20CVS.py) queries the human STRING network for the selected proteins at a confidence threshold of 900 on STRING's 0–1000 API scale.
3. [Analytical_Engine.py](Analytical_Engine.py) summarizes scores and missing values, computes Spearman correlations, and visualizes the network and evidence scores.

## Run locally

Install `pandas`, `requests`, `matplotlib`, `seaborn`, `networkx`, `plotly`, and `ipython` in a Python environment. The two retrieval scripts contain example identifier lists. Point `Analytical_Engine.py` at the downloaded interaction CSV instead of its placeholder path before running it.

## Scope

This is an exploratory prototype. STRING edges represent functional associations and do not necessarily imply direct physical binding or a causal role in aging. Results depend on the input panel and confidence filters.
