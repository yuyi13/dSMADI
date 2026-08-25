# Experimental workflows

The experiments are split by scientific question and reproducibility status.

| Branch | Scientific question | Status |
|---|---|---|
| [`au/`](au/README.md) | How does fusion support dSMADI evaluation from continental Australia to local fields and flux sites? | Reference-only paper workflow, plus a tested external-data flux subworkflow |
| [`global_transferability/`](global_transferability/README.md) | Does the construction transfer to three flux-tower sites outside Australia at footprint, 5 km, and 100 m scales? | Maintained and tested Gadi workflow with external data |

The split is intentional: AU scripts preserve historical processing assumptions, while the global branch has a single configuration, restartable stages, tests, audits, and explicit PBS resources. Generated products are not stored here.
