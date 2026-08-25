# dSMADI Repo Scaffold Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Scaffold the `dSMADI` repository to mirror the high-level `OzNet_AOA` layout, add the manuscript into a tracked `preprint/` directory, and draft a README plus placeholders that explain the dSMADI workflow.

**Architecture:** The repository will use a documentation-first layout: top-level numbered directories mirror `OzNet_AOA`, each currently populated with a concise placeholder `README.md` that explains its future purpose. The root `README.md` will be the main navigation and narrative layer, tying the scaffold directly to the ESSOAr preprint and its four-step workflow.

**Tech Stack:** Markdown, Git, shell utilities

---

### Task 1: Create the Scaffold and Placeholder Files

**Files:**
- Create: `preprint/Yu-2026-ESSOAr-Preprint-15001424v1.pdf`
- Create: `0_ancillary/README.md`
- Create: `1_smadi_design/README.md`
- Create: `2_experimental_scripts/README.md`
- Create: `3_figure_scripts/README.md`
- Create: `figures/README.md`

- [ ] **Step 1: Create the top-level scaffold directories**

Run:

```bash
mkdir -p preprint 0_ancillary 1_smadi_design 2_experimental_scripts 3_figure_scripts figures
```

Expected: command exits with status `0`.

- [ ] **Step 2: Copy the manuscript PDF into the tracked `preprint/` directory**

Run:

```bash
cp /g/data/ym05/github/dSMADI/preprint/Yu-2026-ESSOAr-Preprint-15001424v1.pdf preprint/
```

Expected: `preprint/Yu-2026-ESSOAr-Preprint-15001424v1.pdf` exists in the worktree.

- [ ] **Step 3: Write the placeholder directory READMEs**

Create `0_ancillary/README.md`:

```md
# 0_ancillary

[placeholder for future ancillary datasets, metadata tables, and external data notes used by the dSMADI workflow]
```

Create `1_smadi_design/README.md`:

```md
# 1_smadi_design

[placeholder for future SMADI design notes, formulation details, and conceptual material explaining the transition from SMADI to dSMADI]
```

Create `2_experimental_scripts/README.md`:

```md
# 2_experimental_scripts

[placeholder for the four-step dSMADI workflow]

Planned workflow groups:

1. Baseline SMADI generation and large-scale comparison.
2. Spatiotemporal fusion to generate 100 m weekly dSMADI.
3. Validation against ECOSTRESS ESI and OzFlux observations.
4. Variance decomposition and component attribution across scales.
```

Create `3_figure_scripts/README.md`:

```md
# 3_figure_scripts

[placeholder for future figure reproduction scripts and shared plotting helpers]
```

Create `figures/README.md`:

```md
# figures

[placeholder for future exported figures used in the README and manuscript-linked outputs]
```

- [ ] **Step 4: Verify that the scaffold exists**

Run:

```bash
find . -maxdepth 2 -type f | sort
```

Expected output includes:

```text
./0_ancillary/README.md
./1_smadi_design/README.md
./2_experimental_scripts/README.md
./3_figure_scripts/README.md
./figures/README.md
./preprint/Yu-2026-ESSOAr-Preprint-15001424v1.pdf
```

- [ ] **Step 5: Commit the scaffold**

Run:

```bash
git add preprint 0_ancillary 1_smadi_design 2_experimental_scripts 3_figure_scripts figures
git commit -m "chore: add dSMADI scaffold placeholders"
```

Expected: a new commit is created with the scaffold files.

### Task 2: Draft the Root README and License

**Files:**
- Create: `README.md`
- Create: `LICENSE`

- [ ] **Step 1: Write `README.md`**

Create `README.md` with this content:

````md
# Downscaled Soil Moisture Agricultural Drought Index (dSMADI)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Status](https://img.shields.io/badge/Status-Scaffold-informational)](#repository-structure)
[![Preprint](https://img.shields.io/badge/Preprint-ESSOAr-0A70A3?style=flat)](https://doi.org/10.22541/essoar.15001424/v1)

## Contents

- [Overview](#overview)
- [Repository structure](#repository-structure)
- [Background](#background)
- [SMADI design](#smadi-design)
- [Experimental scripts](#experimental-scripts)
- [Figure scripts](#figure-scripts)
- [Preprint and data](#preprint-and-data)
- [How to cite](#how-to-cite)

## Overview

This repository is structured to support reproducible research for "Assessing how spatiotemporal fusion enables an agricultural drought index to represent ecosystem evaporative stress dynamics at continent-to-field scales" ([Yu et al., 2026](#how-to-cite)). The study investigates how a modified Soil Moisture Agricultural Drought Index (SMADI) can be translated into a downscaled product (`dSMADI`) that links continental drought monitoring with field-scale ecosystem evaporative stress dynamics across Australia.

At this stage, the repository is a documentation-first scaffold modelled on `OzNet_AOA`. The README and directory layout define the intended workflow, while scripts, figures, and ancillary assets are represented with placeholders until the implementation is added.

## Repository structure

The current repository layout is:

```text
dSMADI/
├── 0_ancillary/                  Ancillary inputs, metadata, and external-data notes
├── 1_smadi_design/               SMADI concept, formulation, and design placeholders
├── 2_experimental_scripts/       Four-step dSMADI workflow placeholders
├── 3_figure_scripts/             Figure reproduction placeholders
├── figures/                      Exported figure placeholders for README-linked assets
├── preprint/                     ESSOAr manuscript PDF
├── LICENSE                       MIT license
└── README.md                     Project overview, workflow summary, and citation details
```

## Background

Remote-sensing drought indices are widely used for agricultural drought monitoring, but coarse spatial resolution can obscure within-field stress heterogeneity. The dSMADI study addresses this by combining climatology-removed soil moisture, land surface temperature, and lagged vegetation information, then using spatiotemporal fusion to produce a 100 m weekly drought index that can be compared with ecosystem evaporative stress observations.

According to the preprint, the workflow spans continental-to-field scales across Australia during 2016-2023 and focuses on four linked objectives: baseline SMADI generation, downscaling through fusion, evaluation against independent stress observations, and variance decomposition of component contributions.

## SMADI design

The directory `1_smadi_design/` replaces the single demo-style entry point used in `OzNet_AOA`. It is intended to hold:

- conceptual notes on the original SMADI formulation;
- placeholders for how soil moisture, land surface temperature, and NDVI are combined;
- future worked examples or diagrams explaining the progression from SMADI to dSMADI.

Current status:

`[placeholder for future SMADI design notes]`

## Experimental scripts

The directory `2_experimental_scripts/` will follow the same numbered workflow idea used in `OzNet_AOA`, but mapped to the four objectives of the dSMADI manuscript:

1. Generate baseline SMADI across Australia and compare it with reference drought metrics such as SPEI.
2. Apply spatiotemporal fusion to produce weekly 100 m dSMADI.
3. Evaluate dSMADI against ECOSTRESS ESI and OzFlux flux tower observations.
4. Quantify the contributions of the SM, LST, and NDVI components through variance decomposition.

These workflow components are placeholders for now and are not yet implemented as runnable scripts.

## Figure scripts

The directory `3_figure_scripts/` is reserved for future figure-by-figure reproduction scripts and shared helpers. The corresponding exported assets will live under `figures/` once they are available.

Current status:

`[placeholder for future figure scripts and exported figures]`

## Preprint and data

The manuscript currently included in `preprint/` is:

- `Yu-2026-ESSOAr-Preprint-15001424v1.pdf`

Preprint DOI:

- https://doi.org/10.22541/essoar.15001424/v1

Data links and permanent archival records will be added here when they are ready.

Current status:

`[placeholder for future data and permalink details]`

## How to cite

```bibtex
@article{Yu2026_dSMADI_preprint,
  author = {Yi Yu and Tim R. McVicar and Thomas G. Van Niel and Luigi J. Renzullo and Siyuan Tian and Brendan P. Malone and Jian Peng and Patrick Filippi and Thomas F. A. Bishop},
  title = {Assessing how spatiotemporal fusion enables an agricultural drought index to represent ecosystem evaporative stress dynamics at continent-to-field scales},
  journal = {ESS Open Archive},
  year = {2026},
  doi = {10.22541/essoar.15001424/v1}
}
```
````

- [ ] **Step 2: Verify the README sections and manuscript references**

Run:

```bash
rg '^## ' README.md
rg '10.22541/essoar.15001424/v1|ECOSTRESS|OzFlux|SPEI|spatiotemporal fusion' README.md
```

Expected: section headings are listed and the key manuscript terms appear in the README.

- [ ] **Step 3: Write `LICENSE`**

Create `LICENSE` with this content:

```text
MIT License

Copyright (c) 2026 Yi Yu

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

- [ ] **Step 4: Verify the new files**

Run:

```bash
sed -n '1,220p' README.md
sed -n '1,80p' LICENSE
```

Expected: the README contains the dSMADI scaffold narrative and the license is standard MIT text.

- [ ] **Step 5: Commit the documentation**

Run:

```bash
git add README.md LICENSE docs/superpowers/plans/2026-04-12-dsmadi-repo-scaffold.md
git commit -m "docs: add initial dSMADI README"
```

Expected: a new commit is created for the root documentation.
