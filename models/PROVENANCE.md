# Model provenance

Generated from the live registry (`config/models.yaml`) - regenerate rather
than hand-edit. `internal NAME` is the string HMMER writes into hits tables;
where it differs from the filename, the filename is the authority and the
internal name is retained unchanged so that results already produced under
it remain traceable. Frozen models are never renamed in place.

## Enabled (loaded by the shipped config)

| class | registry name | file | internal NAME | NSEQ | LENG | md5 |
|---|---|---|---|---|---|---|
| RXLR | `RXLR_PF16810` | `RxLR_PF16810.hmm` | `RXLR` | `18` | `141` | `7ff76f36546e` |
| CRN | `CRN_PF20147` | `CRN_PF20147.hmm` | `Crinkler` | `185` | `106` | `22f9308d4e88` |
| CRN | `CRN_128_sharp` | `pfam_128_CRN_model.hmm` | `pfam_128_CRN` | `482` | `423` | `7e0cc3416489` |
| CRN | `CRN_nterm` | `CRN_nterm.hmm` | `crn_v2b` | `85` | `49` | `c2ef8a5535aa` |
| WY | `WY_domain` | `WY_domain.hmm` | `WY_r3` | `3411` | `135` | `1a8db2e71633` |
| WY_STRICT | `WY_domain_strict` | `WY_domain.hmm` | `WY_r3` | `3411` | `135` | `1a8db2e71633` |

## Present but NOT enabled

| file | internal NAME | NSEQ | LENG | md5 | status |
|---|---|---|---|---|---|
| `128_CRN_model.hmm` | `clustered_CRN` | 482 | 653 | `ef7aded24de0` | superseded - see config/models.yaml |
| `WYL_PF18488.hmm` | `WYL_3` | 14 | 63 | `458c51166f6e` | superseded - see config/models.yaml |

## Training sets

| model | training FASTA | sequences |
|---|---|---|
| CRN_nterm | `models/CRN_nterm.training.faa` | 85 |
| CRN_128_sharp / CRN_clustered_128 | `data/seeds/crn_training_482.faa` | 482 |
| holdout material (was misnamed _156) | `data/validation/crn/crn_nterm_79.faa` | 79 |

`models/crn_v1.0.build/` is per-cluster build scratch from a superseded
run, not a model set. It is gitignored.
