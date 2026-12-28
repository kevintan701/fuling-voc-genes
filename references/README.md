# References

Every source cited by the project site, with its DOI. The PDFs themselves are
not kept in this repository.

## Why there are no PDFs here

Copyright in a published paper belongs to the publisher, not to the authors, so
a co-author's permission does not allow redistribution. Some of the papers cited
here are open access under a licence that permits it; most are not. Rather than
sort them case by case and risk getting one wrong, none are committed.

Put your own copies in `references/papers/`, named by the citation key in
`sources.tsv` (`teshima2022.pdf`), and the site's source buttons will find them
locally. That folder is not tracked.

## Getting the papers

`sources.tsv` lists every source: citation key, short name, DOI, PMCID where one
exists, the link, and the full citation.

    python3 code/fetch_references.py --dry-run
    python3 code/fetch_references.py --email your.address@example.org

The script downloads the open-access copies, from PubMed Central where a PMCID
is on record and otherwise from whatever open location Unpaywall reports, into
`references/papers/`. Everything else it reports as skipped and leaves alone.
For those, use your own or your institution's access.

## Unpublished material

Data and documents shared by collaborators stay out of this repository: raw
assay counts, sequencing reports, and manuscript material that is not yet
published. Everything under `references/` is ignored by default and only the
files named in `.gitignore` are tracked, so a new folder dropped in there cannot
be committed by accident.
