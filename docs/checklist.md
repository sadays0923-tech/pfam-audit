# Six-item reporting checklist

Report these six items whenever a family-level claim is made from plant RNA-seq.

| # | Item | What to report | Why it matters |
|---|---|---|---|
| 1 | Genotype and stage | Every genotype, tissue, stress temperature and duration | Prevents generalising a genotype- or stage-specific call to a species |
| 2 | Member count and domain retention | n entering the test at the chosen coverage; retention across thresholds | Exposes annotation completeness differences between references |
| 3 | Direction and member consensus | Family mean log2FC plus the share of members sharing its sign | Prevents reading near-zero means or internally opposed members as a pathway shift |
| 4 | Test paradigm, null model, BH scope | Competitive vs self-contained, null construction, where BH was applied | Prevents conflation of enrichment against background with departure from zero |
| 5 | Statistical power boundary | Power available at the family size; interpret non-significant calls accordingly | Prevents "no change" being inferred from "no power" |
| 6 | Generalisation scope | Direction across all assayed genotypes before claiming a family effect | Prevents overclaiming dataset-specific thresholds |
