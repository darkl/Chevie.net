# Verification

The .NET 10 milestone uses new public API tests, written before each layer's
implementation. Initial runs failed on missing APIs; the implemented layers
then passed the same tests. Generated parity outputs remain local in ignored
`artifacts/`, and no upstream fixture collections are committed.

- Arithmetic milestone: 11 xUnit cases pass against the source project and the
  installed `0.1.0-alpha.1` NuGet package. The package-only QuickStart runs.
- Cyclotomic milestone: 27 xUnit cases pass against the source project and the
  installed `0.1.0-alpha.2` package. The package-only QuickStart runs.
- Live GAP3/CHEVIE check: all 126 powers E(n)^k, -n <= k <= n, for
  n = 1, 2, 3, 4, 5, 6, 7, 8, 10, 12 agree exactly with installed-package outputs
  at GAP3 revision `64365f30757f5374c86511b377d7d98eb15c1e02`.

Reproduce local and package checks with `bash eng/verify.sh`. For live parity,
first run that script, then run `examples/ParityProbe` with the local artifacts
folder as an additional NuGet source; capture its JSON stdout and pass it to
`python3 eng/check-chevie.py /path/to/gap3-jm /path/to/probe.json`.

GitHub Actions activation is blocked by the supplied token's missing `workflow`
scope. The ready workflow is `eng/github-actions-ci.yml`; move it to
`.github/workflows/ci.yml` using a credential permitted to manage workflows.
No hosted CI run is claimed.
