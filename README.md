# Chevie.Net

Chevie.Net provides exact arithmetic, finite crystallographic Coxeter
groups and symbolic tables on unipotent classes in C#. Building and
running the examples requires the .NET 10 SDK.

```sh
bash eng/verify.sh
# In a consuming project, install the package produced by verification.
dotnet add package Chevie.Net --version 0.1.0-alpha.14 --source /absolute/path/to/Chevie.Net/artifacts
```

The verification script tests both the source project and a freshly installed
NuGet package, then runs the package-only example. It runs serially and is also
the entry point for GitHub Actions. No NuGet.org release has been published.

```csharp
using Chevie;

var half = new Rational(1, 2);
Console.WriteLine(half + half); // 1
var q = LaurentPolynomial.Variable;
Console.WriteLine(((q - 1) * (q + 1)).Evaluate(3)); // 8
var z = Cyclotomic.RootOfUnity(3);
Console.WriteLine(z + z.Conjugate()); // -1

var w = CoxeterGroup.B(3);
Console.WriteLine(w.Order);                  // 48 (BigInteger)
Console.WriteLine(w.PositiveRootCount);      // 9
Console.WriteLine(w.LongestElement.Length);  // 9
var x = w.FromWord(0, 1, 2);
Console.WriteLine(x.Length);                 // 3
Console.WriteLine(x * x.Inverse() == w.Identity); // True
Console.WriteLine(x.IsBruhatLessThanOrEqualTo(w.LongestElement)); // True
```

| Layer | Implemented |
| --- | --- |
| Exact arithmetic | Arbitrary precision rationals; rational polynomials and Laurent polynomials; cyclotomic fields, mixed conductors, inverses, conjugation, canonical equality |
| Coxeter families | A (rank ≥ 0), B/C (rank ≥ 1), D (rank ≥ 2), E6/E7/E8, F4, G2; products; custom finite integral Cartan matrices |
| Coxeter operations | Roots, generator permutations, exact orders and reflection degrees, Poincaré polynomials, words, reduced words, multiplication, inverses, lengths, longest elements, Bruhat order |

## Tables on unipotent classes

Each factory takes the **dimension of the natural space** and builds a full
table. Indices start at zero. The algorithms work for arbitrary positive rank
and include the one-dimensional GL and GU tori. The last column below gives
the range of the checked-in coefficient comparisons. Larger tables are
computed by the same algorithms and can require substantially more time
and memory.

| Factories | Groups and dimensions | Entry variable | Complete reference tables |
| --- | --- | --- | --- |
| `GreenTable.GL(n)`, `GreenTable.GU(n)` | GL and GU, n ≥ 1 | q | n = 1–10 |
| `UnipotentValues.GL(n)`, `UnipotentValues.GU(n)` | GL and GU, n ≥ 1 | q | n = 1–10 |
| `GreenTable.Sp(2 * n)` | Split Sp(2n, q), n ≥ 1 and q odd | v = √q | ranks 1–6, dimensions 2–12 |
| `GreenTable.GSp(2 * n)` | Split GSp(2n, q), n ≥ 1 and q odd | q | ranks 1–6, dimensions 2–12 |
| `GreenTable.SpCharacteristicTwo(2 * n)` | Split Sp(2n, q), n ≥ 1 and q even | q | ranks 1–6, dimensions 2–12 |
| `UnipotentValues.Sp(2 * n)` | Split Sp(2n, q), n ≥ 1 and q odd | q | ranks 1–6, dimensions 2–12 |
| `UnipotentValues.GSp(2 * n)` | Split GSp(2n, q), n ≥ 1 and q odd | q | ranks 1–6, dimensions 2–12 |
| `UnipotentValues.SpCharacteristicTwo(2 * n)` | Split Sp(2n, q), n ≥ 1 and q even | q | ranks 1–6, dimensions 2–12 |

`ClassSizes` always uses q. For GL and GU the Weyl group has type A of
rank n − 1. Tests also check selected identities and labels in dimension 11.
See [verification](VERIFICATION.md) for details and
[QuickStart](examples/QuickStart/Program.cs) for a runnable example of each factory.

## Unipotent character values for GL and GU

```csharp
using Chevie;

var characters = UnipotentValues.GL(3);
Console.WriteLine(characters[1, 0]);             // q^2 + q
Console.WriteLine(characters[1, 1]);             // q
Console.WriteLine(characters[1, 1].Evaluate(3)); // 3

var gu = UnipotentValues.GU(3);
Console.WriteLine(gu.RowNames[1]);       // ^2A2
Console.WriteLine(gu[1, 0]);             // q^2 - q
Console.WriteLine(gu[1, 1].Evaluate(3)); // -3
```

Rows index irreducible unipotent characters from Steinberg to trivial.
Columns index unipotent Jordan types, starting with the identity. In the
example, the GL character indexed by (2, 1) has degree q² + q and value
q on class (2, 1). The corresponding GU character has degree q² − q and
value −q on that class. Its label `^2A2` identifies the cuspidal character.
Use `RowPartitions` to find the partition behind a unitary character name.

Both tables use the split Lusztig–Shoji factor X before the Green row
transform. GU(1) and GU(2) retain the split character values. In dimension
n ≥ 3, a row with degree polynomial of highest exponent A is evaluated at
−q and multiplied by (−1)ᴬ. Class sizes use only the substitution. The
common `UnipotentClassTable` base provides read-only axes, class sizes
and zero-based indexing.

## Green functions for GL and GU

```csharp
using Chevie;

var green = GreenTable.GL(3);
Console.WriteLine(green[1, 0]);             // -q^3 + 1
Console.WriteLine(green[1, 0].Evaluate(2)); // -7
Console.WriteLine(green.ClassSizes[0]);     // 1

var unitary = GreenTable.GU(3);
Console.WriteLine(unitary[1, 0]);                  // q^3 + 1
Console.WriteLine(unitary[1, 0].Evaluate(2));      // 9
Console.WriteLine(unitary.ClassSizes[2].Evaluate(2)); // 54
```

The argument is the natural dimension n. Rows index torus cycle types and
columns index unipotent Jordan types. Both use increasing lexicographic order
on partitions, with zero-based indices. Here the row is (2, 1) and the column
is (1, 1, 1). Use `RowPartitions` and `ColumnPartitions` for the parts and
`RowNames` and `ColumnNames` for display. GL(1) and GU(1) use empty
partitions, labels `Id` and `1`, and the single value 1.

GU(n, q) denotes the isometries of a nondegenerate Hermitian form over the
field of order q². GU(2) retains the GL(2) signs because the A₁ diagram
action is trivial. For n ≥ 3 the Ennola substitution q → −q applies to
both Green polynomials and class sizes. A unitary class label with a
multi-digit part uses parentheses, so (10, 1) has Green row label `101` and
column label `(10,1)`.

## Symplectic Green functions in odd characteristic

```csharp
using Chevie;

var sp = GreenTable.Sp(4);
Console.WriteLine(sp.ColumnNames[5]);        // 4(11)
Console.WriteLine(sp.ColumnNames[6]);        // 4(2)
Console.WriteLine(sp[5, 5]);                 // v
Console.WriteLine(sp[5, 6]);                 // -v
Console.WriteLine(sp[5, 5].InV.Evaluate(3)); // 3 at q = 9
```

Pass the positive even dimension of the natural symplectic space. The
result includes generalized Green functions with half-integral powers of
q. Each entry exposes its exact polynomial in v = √q through `InV`.
For example, `sp[5, 3].InV[5]` is the coefficient of q^(5/2). Calling `InV.Evaluate(3)`
sets v = 3, so the corresponding field has order 9.

Rows are grouped by generalized Springer series. `RowBipartitions` gives
the positive and negative cycle lengths in the relative Weyl group.
Sp(2) retains the rank-one labels `11`, `2` and `cuspidal` in `RowNames`
and exposes their partitions in `RowPartitions`. Columns distinguish the
rational forms of each Jordan type. In the example, columns 5 and 6
represent the two regular classes of Jordan type (4). `Classes` gives
the geometric and component class indices in column order.

The calculation enumerates signed cycle types and Springer symbols for
the requested rank. The number of local systems and the cost of exact
block elimination grow rapidly with rank.

## Symplectic similitudes in odd characteristic

```csharp
using Chevie;

var gsp = GreenTable.GSp(4);
Console.WriteLine(string.Join(", ", gsp.ColumnNames)); // 22(11), 22(2), 1111, 211, 4
Console.WriteLine(gsp[0, 3].Evaluate(3));              // 16
Console.WriteLine(gsp.ClassSizes[4].Evaluate(3));      // 5760
```

GSp(2n, q) has connected center. Only the Springer series on which the
center of Sp acts trivially descend to GSp. Their Green functions have
integral powers of q. The quotient can fuse rational forms of a Jordan
type. In GSp(4), both regular Sp classes form one class of size
q⁸ − q⁶ − q⁴ + q², while the two forms of (2,2) remain distinct.
GSp(2) is GL(2) and uses its cycle partitions in `RowPartitions`.

## Symplectic Green functions in characteristic two

```csharp
using Chevie;

var even = GreenTable.SpCharacteristicTwo(4);
Console.WriteLine(string.Join(", ", even.ColumnNames)); // 1111, 22, (22), 211, 4(11), 4(2)
Console.WriteLine(even.RowNames[5]);                    // C0:|
Console.WriteLine(even[5, 4]);                          // q
Console.WriteLine(even[5, 5].Evaluate(4));              // -4
```

Choose the characteristic when constructing the table. In characteristic
two the classes `22` and `(22)` have the same Jordan partition and distinct
geometric class indices. Parentheses around a block mark epsilon zero.
`EpsilonZeroParts` records the marked size once per pair in each column.
The suffixes in `4(11)` and `4(2)` distinguish two rational classes of a
single geometric class.

All entries and class sizes are polynomials in q. To specialize them, pass
a power of two to `Evaluate`. In dimension two both axes have labels `11`
and `2`. The one-argument `GreenTable.Sp` retains the odd-characteristic
conventions.

## Symplectic unipotent characters in odd characteristic

```csharp
using Chevie;

var cuspidal = UnipotentValues.Sp(4);
Console.WriteLine(cuspidal.RowNames[5]);          // (0,1,2|)
Console.WriteLine(cuspidal.ColumnNames[2]);       // 1111
Console.WriteLine(cuspidal[5, 2].Evaluate(3));    // 6
Console.WriteLine(cuspidal[5, 3].Evaluate(3));    // -3
```

The Sp(4) cuspidal character has degree q(q − 1)²/2. Its value on both
rational forms of (2,1,1) is (q − q²)/2. The columns follow the Green
table, so the identity class in this example is column 2. Find it in
other dimensions by looking for the all-ones partition in `ColumnPartitions`.

`RowSymbols` gives the two increasing rows of each symbol in order of
positive odd defect. For Sp(2), `RowPartitions` gives the type A labels
(1,1) and (2). Only the principal Springer series contributes to the
almost characters on these classes. The family Fourier transform produces
all character rows, including cuspidal ones, as rational polynomials in q.
Half powers of q occur in the generalized Green table.

## Unipotent characters of symplectic similitudes in odd characteristic

```csharp
using Chevie;

var values = UnipotentValues.GSp(4);
Console.WriteLine(values.RowNames[5]);       // (0,1,2|)
Console.WriteLine(values.ColumnNames[3]);    // 211
Console.WriteLine(values[5, 3].Evaluate(3)); // -3
Console.WriteLine(values.ClassSizes[3].Evaluate(3)); // 80
```

The character labels agree with `UnipotentValues.Sp` in the same dimension.
The columns and class sizes follow `GreenTable.GSp`. For example, in
GSp(4) the two Sp classes of type (2,1,1) fuse into a single class of size
q⁴ − 1. The cuspidal character takes the value (q − q²)/2 on this class.
It distinguishes the two forms of (2,2), taking values 0 and q in column order.

## Symplectic unipotent characters in characteristic two

```csharp
using Chevie;

var values = UnipotentValues.SpCharacteristicTwo(4);
Console.WriteLine(values.RowNames[5]);       // (0,1,2|)
Console.WriteLine(values.ColumnNames[2]);    // (22)
Console.WriteLine(values[5, 1].Evaluate(4)); // 2
Console.WriteLine(values[5, 2].Evaluate(4)); // -6
```

The Sp(4) cuspidal row has value q/2 on `22` and (q − q²)/2 on `(22)`.
`EpsilonZeroParts[2]` contains the marked block size 2. Columns and class
sizes follow `GreenTable.SpCharacteristicTwo`. All Springer series
contribute to the character values. Each receives its power of q before
the family Fourier transform. Use `Evaluate` with a power of two to
specialize an entry.

## Coxeter conventions

Generators and permutation indices are zero based. Words act on roots from left
to right. The product `a * b` applies `a` then `b`. Roots are ordered by increasing height,
then decreasing lexicographic coordinates, followed by their negatives. Reduced
words are lexicographically smallest. Elements compare equal only within the
same `CoxeterGroup` instance. Families use CHEVIE's Cartan conventions, including
the B/C bond at nodes 0 and 1.

`EnumerateElements()` is intended for small groups and rejects orders above its
default limit of 100,000 before enumeration. Pass an explicit `maxElements` to
change that bound. Group construction generates roots, not all group elements.
Infinite and non-crystallographic types, full root data and isogenies, reflection
subgroups, full character tables, Hecke tables, and other unipotent data remain unimplemented.

## Acknowledgments

The Green and character tables follow Elad Zelingher’s
[TsChevie](https://github.com/darkl/TsChevie). We also thank Meinolf Geck
for PyCox and Meinolf Geck, Gerhard Hiss, Frank Lübeck, Gunter Malle,
Götz Pfeiffer and Jean Michel for CHEVIE. [PROVENANCE.md](PROVENANCE.md)
lists the source revisions, references and license notices.
