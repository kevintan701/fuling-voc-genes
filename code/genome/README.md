# Genome-side preparation

Nothing here needs the Fuling genome yet. It prepares the inputs for the
targeted homology search so that the search can start on the day the genome
arrives.

## Query proteins

`query_proteins.tsv` lists the proteins used as search queries and as tree
outgroups, one row each, with the pathway step, the Pfam domains to check on
any hit, the strength of the evidence for the step, and where the accession
came from:

- `paper`: the accession is given in the cited paper (`source` is its citation
  key on the project site).
- `uniprot <date>`: the accession was checked against UniProt on that date and
  returned the named protein.

```bash
.venv/bin/python code/genome/fetch_queries.py
```

downloads the sequences to `data/reference/query_proteins.faa` and writes a
report. Last run on 26 December 2026: the 12 sequences then listed all returned
the expected protein; their lengths are recorded in the table as `length_aa`.
AbLDS1 and AbLDS2 were added afterwards and have not been fetched yet. Each returned record is checked against the organism or gene name the
table expects; a `MISMATCH` means the accession is wrong and must be corrected
before use.

## Not yet in the table

These steps have no verified sequence to search with and need a decision or
more reading first:

- matsutake LOX-1, -2, -3 and HPL (protein lengths are published, 1,052, 1,110,
  1,284 and 519 amino acids, but the paper's text gives no accessions; they
  have to be found in its supplement or in GenBank)
- the *Cantharellus* FAD2 desaturase and acetylenase (low priority: the
  polyacetylene route is not active against the pinewood nematode)
- alcohol and short-chain dehydrogenases (too many family members; to be
  filtered by expression, not by homology)
- aromatic amino acid decarboxylase and amine oxidase (reported in
  *Aspergillus oryzae* and mapped in shiitake by correlation only)
