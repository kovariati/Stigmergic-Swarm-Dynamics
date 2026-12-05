# Archived sensitivity datasets

Seven full-precision local-monitor benchmark sensitivity datasets, supplied as fixed inputs for the calculations in Supplement S2. They contain the following fields:

| Key | Meaning |
|---|---|
| `Gh` | nominal sensitivity H |
| `Gs` | sampled sensitivities G_j |
| `gains` | diagonal of the gain matrix B |
| `eps`, `r` | leakage ε and effort weight r |

The five fields are unchanged in numerical content from the archived input arrays; the archive contains no design-step outputs. `campaigns/affine_and_synthetic_ac/data/` contains the same arrays. The design names and file identifiers are listed in the root README. The archived arrays are used for nominal ceilings, small-error ratios, directional and direct vertex tests, and nominal affine surrogates, without regenerating the underlying sensitivity samples. They are numerical samples, not proof of secant enclosure. SHA-256 of the historical input export archive: `63c669af763f6f4124552e40b79f1ee48c4a25862e8dac79915a3a7f9f168ffd` (provenance identifier only; this archive is not required for reproduction of the published calculations).
