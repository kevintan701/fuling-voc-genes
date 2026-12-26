# Fuling VOC Genes

Mining the genome of Fuling (*Wolfiporia hoelen*, syn. *Poria cocos*) for the
genes behind its nematicidal volatiles.

**Project site:** https://kevintan701.github.io/fuling-voc-genes/ (bilingual, Chinese and English)

| | |
| --- | --- |
| Status | Scoping. The genome has been sequenced by the collaborating group and has not yet been handed over. |
| Research plan | Draft 0.3, for discussion |
| Working title | Provisional |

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
| `data/templates/` | Template and column dictionary for raw bioassay counts |
| `references/notes/` | Reading notes, one file per paper |

Not in the repository: raw data, results, paper PDFs and unpublished material.

## The site

A single bilingual page with four views: overview, research plan, study
handbook and references.

```bash
python3 tools/build_site.py     # rebuild docs/index.html after editing site/partials/
```

Every factual statement on the site carries a source button that gives the full
citation, the page or section it rests on, and how deeply that source was read:

- **Read in full**: checked against the PDF
- **Relevant passages read**: methods and results read in the full text
- **Abstract only**: details must be checked against the full text before formal citation

All citation data are held in one place, the `SRC` object in
`site/partials/90_script.html`, from which the reference list is generated.

Visible strings are written `{{Chinese||English}}` in the page source and split
into two spans at build time; the language toggle shows one of them.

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
