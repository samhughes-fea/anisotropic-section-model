# V7 · The worked examples

Every [worked example](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples)
ends with checks against its references (closed forms, published values, shell models) and
raises if one is out of tolerance, so running an example is also a test. The examples with
saved results are re-checked on every docs build and by `tests/test_examples.py`, and CI's
`examples` job re-solves each in full. Their rows are listed in the V document of what they
check.

## Results

```{include} measured/V7.md
```

The worst ratio of error to tolerance shows how much margin each example keeps. Examples 01
and 02 always solve and are checked only in the `examples` job.
