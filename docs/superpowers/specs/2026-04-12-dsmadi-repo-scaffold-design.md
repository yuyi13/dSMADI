# dSMADI Repo Scaffold Design

## Goal

Establish the initial `dSMADI` repository scaffold by mirroring the high-level layout of `OzNet_AOA`, while adapting the content model to the 2026 ESSOAr preprint "Assessing how spatiotemporal fusion enables an agricultural drought index to represent ecosystem evaporative stress dynamics at continent-to-field scales".

## Scope

This design covers the first documentation-focused setup stage only:

- scaffold the top-level repository directories;
- replace the AOA demo concept with a SMADI design-oriented directory;
- preserve the numbered workflow convention used in `OzNet_AOA`;
- draft a README aligned with the paper objectives and repository intent;
- add lightweight placeholder files so the scaffold is visible and self-explanatory.

This design does not yet include executable workflows, final figures, data packaging, or validated script implementations.

## Reference Pattern

The reference repository `OzNet_AOA` uses a reproducible research layout with:

- ancillary inputs under `0_ancillary/`;
- a focused entry-point module under `1_*`;
- a numbered experimental workflow under `2_experimental_scripts/`;
- figure reproduction scripts under `3_figure_scripts/`;
- exported figure assets under `figures/`;
- a README that explains the repository structure, scientific motivation, workflow, and citation details.

`dSMADI` should inherit this structure closely so the two repositories remain visually and conceptually aligned.

## Proposed Repository Structure

```text
dSMADI/
├── 0_ancillary/
├── 1_smadi_design/
├── 2_experimental_scripts/
├── 3_figure_scripts/
├── figures/
├── preprint/
├── LICENSE
└── README.md
```

### Directory Responsibilities

#### `0_ancillary/`

Stores ancillary inputs, metadata notes, and future external-data references required by the dSMADI workflow.

#### `1_smadi_design/`

Replaces the `OzNet_AOA` demo directory with a conceptual and methodological entry point focused on SMADI. This directory will hold placeholders for:

- SMADI formulation notes;
- component descriptions for soil moisture, land surface temperature, and NDVI;
- simple worked examples or conceptual diagrams;
- future scripts or notebooks that explain the progression from SMADI to dSMADI.

#### `2_experimental_scripts/`

Preserves the `OzNet_AOA` numbered workflow style and maps directly to the four objectives described in the preprint:

1. generate baseline SMADI and compare it to drought-state references such as SPEI;
2. implement spatiotemporal fusion to generate 100 m weekly dSMADI;
3. assess dSMADI against ECOSTRESS ESI and OzFlux observations;
4. quantify index behaviour using variance decomposition across scales and ecosystems.

Initial placeholder script names should signal these four workflow groups without claiming runnable status.

#### `3_figure_scripts/`

Holds one script per figure plus any shared plotting helpers. At this stage, placeholders are sufficient.

#### `figures/`

Stores exported figures or README-linked placeholder assets. The first stage may only include placeholder text files until figure assets are prepared.

#### `preprint/`

Retains the manuscript PDF already present in the repository.

## README Design

The README should closely follow the organizational style of `OzNet_AOA`, but be rewritten around dSMADI.

### Planned Sections

1. title and status-oriented badges or placeholders;
2. contents;
3. overview;
4. repository structure;
5. background;
6. SMADI design;
7. four-step workflow;
8. figure scripts;
9. preprint and permalink;
10. how to cite;
11. references or manuscript note.

### README Positioning

The README should frame `dSMADI` as:

- a repository for reproducible research around SMADI and downscaled SMADI;
- a bridge between the preprint narrative and future code release;
- a scaffold that is documentation-first at this stage, with placeholders where scripts, figures, and data products are not yet finalised.

## Placeholder Strategy

The scaffold should remain explicit about what is and is not implemented.

- Use short placeholder files in otherwise empty directories.
- Use direct wording such as `[placeholder for future SMADI design notes]`.
- Avoid fake executable examples, fabricated output, or pretend-complete data assets.
- Ensure the README clearly states when scripts are prospective or reference-only.

## Implementation Notes

- Keep names and numbering consistent with `OzNet_AOA` wherever practical.
- Use concise file names that communicate intent.
- Avoid adding unnecessary complexity before real scripts and figures are ready.
- Preserve the existing `preprint/` directory and do not modify the manuscript PDF.

## Success Criteria

This stage is complete when:

- the `dSMADI` repository contains the agreed top-level scaffold;
- the README communicates the project scope and four-step workflow clearly;
- placeholders exist for major future content areas;
- the repository visibly resembles `OzNet_AOA` while remaining specific to SMADI and dSMADI.
