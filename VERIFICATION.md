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
| `0.1.0-alpha.4` | 70 source/package tests including exact GL Green tables, with a package-only GL(3) example |
| `0.1.0-alpha.5` | 83 source/package tests including exact GU Green tables, with a package-only GU(3) example |
| `0.1.0-alpha.6` | 97 source/package tests including GL unipotent character values and a package-only GL(3) character example |
| `0.1.0-alpha.7` | 110 source/package tests including GU character restrictions and a package-only GU(3) example |
| `0.1.0-alpha.8` | 121 source/package tests including odd-characteristic Sp and a package-only Sp(4) example |

Coxeter tests include all crystallographic families through E8, rank-zero and
low-rank boundaries, arbitrary finite Cartan matrices, reordered bases, products,
exact large orders, generator relations, enumeration limits, and immutable
coordinates. Enumeration checks cover all elements of A3, B3, G2, and D4. Every
Bruhat comparison in A3, B3, and G2 is checked against explicitly constructed
subwords. Unsupported infinite Cartan matrices are rejected.

Run `bash eng/verify.sh` for serial source tests, a fresh package installation,
the same tests against that installed package, and a package-only consumer.
The installed-package restore uses a new cache each run. CI uses the same script.

## GL and GU coefficient parity

`GreenTableTests` compares all 3,582 entries and 138 class sizes for n = 1
through 10 in each family, including signs, degrees, partition order and display labels.
Each polynomial is a dense array of decimal integer strings in ascending
order from degree zero. GL(11) also checks the flag polynomial, total
unipotent count and regular column beyond the fixtures. GU(11) checks
the total unipotent count and the distinct labels for the partition (10, 1).
Separate tests check the unchanged GU(2) signs and the GU(3) class size
with lowest term −q.

`UnipotentValuesTests` compares all 3,582 character values and 138
class sizes in each family for n = 1 through 10, including both partition axes
and their names. Zero polynomials use empty arrays. For GL(3), the
symmetric group character table recovers all three Green rows from the
character values. For GL(11), the tests check the complete Steinberg
and trivial rows. Additional checks cover GU(2) signs, the GU(3) cuspidal
row, the relative Weyl labels of GU(4), and all 56 leading degree
coefficients and the trivial row of GU(11).

To regenerate the test data, build a clean checkout of
[TsChevie](https://github.com/darkl/TsChevie) at the pinned revision with
Node.js 22.18 or later. From the Chevie.Net root run

```sh
git clone https://github.com/darkl/TsChevie.git ../ts-green
git -C ../ts-green checkout --detach b571793bf14802032bca49727c4fa7492c8331e7
(cd ../ts-green && npm ci && npm exec -- tsc -p tsconfig.json)
node eng/oracles/gl-green.mjs ../ts-green
node eng/oracles/gu-green.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures
```

The generators call `greenTable` and `unipotentValues` independently on
`rootdatum('gl', n)` and `rootdatum('u', n)`. They compare the symbolic
results with compatible Chevie.jl fixtures before writing either family's
data. The GU checks cover 20 field branches in dimensions 2–6, 8 and 10.
They require even exponents in v = √q and integral coefficients with all
nonconstant cyclotomic coordinates zero before converting to powers of q.
Normal test runs use the checked-in data and need only .NET.

## Symplectic coefficient parity

`SymplecticGreenTests` checks all 17,603 generalized Green entries and
231 rational class sizes for Sp(2) through Sp(12) in odd characteristic.
Each sparse term pairs a nonnegative exponent with a rational coefficient
string. Green exponents count powers of v = √q and class-size exponents
count powers of q. Checks include the rank-one labels, all signed cycle
types in higher ranks, both class indices, Jordan partitions and the
class-size sum q^(2n²) for Sp(2n).

With the pinned checkout built as above, regenerate the symplectic data using

```sh
node eng/oracles/sp-green.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sp-green.json
```

The generator calls `greenTable` with `squareRoots: true` on the split
symplectic datum in characteristic 3. It also compares all seven compatible
Chevie.jl fixture cases for dimensions 4, 6, 8 and 12, including the
characteristic 5 check in dimension 4.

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
values. No GAP3 fixture collection is redistributed.

The [CI workflow](.github/workflows/ci.yml) runs the same verification script on pushes and pull requests.
