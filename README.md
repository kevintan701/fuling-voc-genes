# Fuling VOC Genes

Mining the genome of Fuling (*Wolfiporia hoelen*, syn. *Poria cocos*) for the
genes behind its nematicidal volatiles.

**Project site:** https://kevintan701.github.io/fuling-voc-genes/

## Status

*Last updated 26 December 2026.*

| Workstream | State |
| --- | --- |
| Research plan | Draft 0.3, under discussion with the collaborating group |
| Literature base | Template papers and pathway literature reviewed; each source's reading depth is recorded on the site |
| Bioassay statistics (S1 dose-response, S2 time course) | Models pre-specified and implemented, including a survival-model sensitivity analysis for S2; verified on simulated data; awaiting raw counts |
| Re-analysis of published data | Decline of nematode density in inoculated logs (Tan et al. 2025, Table 1): exploratory summary in [`results/tan2025_wood_decline.md`](results/tan2025_wood_decline.md) |
| Genome | Sequenced by the collaborating group (strain Xiangjing-28); not yet handed over |
| Candidate-gene mining, phylogeny, comparative genomics | Query proteins and tree outgroups listed and checked ([`code/genome/`](code/genome/)); the search itself begins on receipt of the genome |
| Transcriptome | Under discussion |

## Background

Pine wilt disease, caused by the pinewood nematode *Bursaphelenchus xylophilus*,
is a major threat to pine forests. Li et al. (2026) showed that volatiles
released by *W. hoelen* strain Xiangjing-28 kill 90% of second-stage juveniles
within 72 hours, and identified five active compounds: four C8 volatiles
(1-octen-3-ol, 3-octanol, 3-octanone, (Z)-5-octen-1-ol) and phenylacetaldehyde.
The genes that produce these compounds in *W. hoelen* are unknown.

This project asks which genes they are. The compounds point to scattered
single-enzyme steps (fatty acid dioxygenases, lyases and reductases for the C8
route; phenylalanine catabolism for phenylacetaldehyde) rather than to
biosynthetic gene clusters, so the core method is targeted homology search,
domain checks, phylogeny and comparative genomics, with expression evidence
where available.

> Li S-N, Shen B-M, Yu J-X, Tan Y, Shen A-R, Liu L-N, Tan Z-M. Volatile organic
> compounds from *Wolfiporia hoelen* exhibit nematicidal activity against
> *Bursaphelenchus xylophilus*. *Plant Disease* (2026).
> https://doi.org/10.1094/PDIS-09-25-2002-RE

## What is in this repository

| Path | Contents |
| --- | --- |
| `docs/` | The built project site, served by GitHub Pages. Do not edit by hand. |
| `site/partials/` | Page source, concatenated in file-name order |
| `site/mols.py` | Skeletal-formula generator for the molecule drawings |
| `tools/build_site.py` | Site build script (Python standard library only) |
| `code/` | Analysis code and locked environments; see [`code/README.md`](code/README.md) |
| `code/bioassay/` | Dose-response (S1) and time-course (S2) models for the bioassay counts |
| `code/tests/` | Test suite, including parameter-recovery tests on simulated data |
| `code/genome/` | Query proteins for the homology search and the script that downloads them |
| `code/exploratory/` | Analyses outside the pre-specified plan |
| `data/templates/` | Template and column dictionary for raw bioassay counts |
| `data/published/` | Small tables transcribed from published papers |
| `results/*.md` | Written summaries of completed analyses |
| `references/notes/` | Reading notes, one file per paper |

Not in the repository: raw data, unpublished results, paper PDFs and other unpublished material.

## The site

One page with four views: overview, research plan, study handbook and
references. Every factual statement carries a source button that gives the full
citation, the page or section it rests on, and how deeply that source was read
(in full, relevant passages, or abstract only).

```bash
python3 tools/build_site.py     # rebuild docs/index.html after editing site/partials/
```

## The analysis code

Python is the main language; R serves a single cross-check script.

```bash
bash code/setup_env.sh                        # build the locked Python and R environments
.venv/bin/python -m pytest code/tests -q      # run the tests
```

The bioassay models, their priors and the acceptance criteria were written down
in [`code/README.md`](code/README.md) before any raw data were received. So far
the code has been run on simulated data only, to confirm that known parameters
are recovered. Simulated files are labelled `SIMULATED`, are never tracked, and
are not results.

## Data and code policy

- Raw genome, transcriptome and bioassay data belong to the institution that
  generated them and are not stored here.
- Analysis code is versioned from the first day, with software versions pinned.
- Analyses are labelled pre-specified or exploratory in their output.

## People

Roles are proposals and remain to be agreed.

- **Dr. Zhu-Ming Tan's research group**, Hunan Academy of Forestry, Changsha:
  strains, culture, volatile measurement, nematode bioassays, genome sequencing
- **Kevin Tan** ([@kevintan701](https://github.com/kevintan701)): computational
  and statistical analysis, in a personal capacity

## Licence

No licence has been chosen yet for the text and code; all rights are reserved
until one is. Figures reproduced from the four template papers are used under
CC BY 4.0 with per-figure attribution on the site. Paper PDFs are not
redistributed.
