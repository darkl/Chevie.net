# Verification

The .NET 10 foundation uses new public API tests, written before each layer's
implementation. Initial runs failed on missing APIs. The Coxeter resumption
added exhaustive Bruhat subword tests and a failing null-factor regression,
then fixed that public argument-validation failure.

| Checkpoint | Verified behavior |
| --- | --- |
| `0.1.0-alpha.1` | 11 source/package tests; package-only arithmetic example |
| `0.1.0-alpha.2` | 27 source/package tests; 126 exact live GAP3/CHEVIE root-of-unity powers |
| `0.1.0-alpha.3` | 56 source/package tests; package-only arithmetic, cyclotomic, and B3 examples |

Coxeter tests include all crystallographic families through E8, rank-zero and
low-rank boundaries, arbitrary finite Cartan matrices, reordered bases, products,
exact large orders, generator relations, enumeration limits, and immutable
coordinates. Enumeration checks cover all elements of A3, B3, G2, and D4. Every
Bruhat comparison in A3, B3, and G2 is checked against explicitly constructed
subwords. Unsupported infinite Cartan matrices are rejected.

Run `bash eng/verify.sh` for serial source tests, a fresh package installation,
the same tests against that installed package, and a package-only consumer.
The installed-package restore uses a new cache each run. CI uses the same script.

## External exact parity

`examples/CoxeterParity` consumes the installed package and the shared Julia
owner's `rootdata-v1` results. It checks 23 finite groups: A0–A5, B1–B4, C1–C4,
D2–D5, E6/E7/E8, F4, G2. Cartan matrices, complete root coordinates, reflection
degrees, exact orders and all generator actions agree in 5,068 exact checks. A
negative control confirms that changing an A1 Cartan entry is rejected. Coordinates identify
roots across ordering conventions.

The reference was produced by the shared warm Julia 1.11.7 process, with
Chevie.jl pinned to `00aacd4d90da277a3ea1567802c254d94c052cc9`.
The source NDJSON SHA-256 is
`cee0a8d23081d53dded175cfe5661a5b39efc9f15a271fe7959507b0e5567a94`.
These are existing verified reference results; this comparison did not start
another Julia process or regenerate the reference.

After package verification, reproduce this comparison with:

```sh
dotnet run --project examples/CoxeterParity -c Release \
  -p:RestoreAdditionalProjectSources="$PWD/artifacts" \
  -p:RestorePackagesPath="$PWD/artifacts/parity-packages" \
  -- --rootdata /path/to/rootdata-v1.ndjson
```

A separate fixed job, `eng/oracles/coxeter-foundations.jl`, is prepared for the
shared Julia owner to review and execute. It adds exact words, lengths, element
orders, longest elements and full small-group Bruhat matrices. The corresponding
consumer uses `--foundations /path/to/coxeter-foundations.ndjson`. Execution of
that new job is pending; no live Julia element/Bruhat comparison is yet claimed.
Generated outputs remain external or under ignored `artifacts/`.

The previous GAP3 check used revision
`64365f30757f5374c86511b377d7d98eb15c1e02` and all powers E(n)^k for
-n ≤ k ≤ n, n = 1, 2, 3, 4, 5, 6, 7, 8, 10, 12. Its independent driver is
`eng/check-chevie.py`, and `examples/ParityProbe` emits the installed-package
values. No upstream fixture collection is redistributed.

The CI configuration is restored at `.github/workflows/ci.yml`. A hosted run for
this checkpoint remains pending publication with a working repository credential.
