# 08 Exploratory descriptor diagnostics

The study recomputes the two exploratory diagnostics the documentation reports: the
leave-one-out ridge regression of the static response on six standardized descriptors,
and the rank association of each descriptor with each response measure, pooled over the
library and within each family of ten.

It validates claim C13 (the reported ridge diagnostics are what this implementation
produces) and claim C14 (the descriptor-response associations are exploratory and not
uniform across the families, so the pooled coefficient does not describe any one
family).

Run it with:

```bash
python case_studies/08_exploratory_descriptor_diagnostics/run.py
```
