# Chevie.Net

Exact arithmetic, finite crystallographic Coxeter groups, Green functions
for GL, GU and split symplectic groups in odd characteristic, and unipotent
character values for GL and GU in C#. Requires the .NET 10 SDK.

```sh
bash eng/verify.sh
# In a consuming project, use the package produced by verification:
dotnet add package Chevie.Net --version 0.1.0-alpha.8 --source /absolute/path/to/Chevie.Net/artifacts
```

The verification script tests both the source project and a freshly installed
NuGet package, then runs the package-only example. It runs serially and is also
the entry point for GitHub Actions. No NuGet.org release has been published.

```csharp
using Chevie;

var half = new Rational(1, 2);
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
| Green functions | GL(n, q) and GU(n, q) for positive n, with symbolic class sizes and partition labels |
| Generalized Green functions | Split Sp(2n, q) for odd q and positive n, with rational class sizes and all Springer series |
| Unipotent characters | Symbolic values on unipotent classes of GL(n, q) and GU(n, q) |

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

The computation uses the type A Weyl group of rank n − 1 and exact polynomial
arithmetic. It builds the entire table, with one row and one column per
partition of n. Time and memory grow quickly with the number of partitions.
The package-only [QuickStart](examples/QuickStart/Program.cs) runs as part
of `bash eng/verify.sh`.

## Symplectic Green functions in odd characteristic

```csharp
using Chevie;

var sp = GreenTable.Sp(4);
Console.WriteLine(sp.ColumnNames[5]);      // 4(11)
Console.WriteLine(sp[5, 5]);               // v
Console.WriteLine(sp[5, 6]);               // -v
Console.WriteLine(sp[5, 5].InV.Evaluate(3)); // 3 at q = 9
```

Pass the positive even dimension of the natural symplectic space. The
result includes generalized Green functions with half-integral powers of
q. Each entry exposes its exact polynomial in v = √q through `InV`.
For example, `sp[5, 3].InV[5]` is the coefficient of q^(5/2). The
`ClassSizes` polynomials use q directly.

Rows are grouped by generalized Springer series. `RowBipartitions` gives
the positive and negative cycle lengths in the relative Weyl group.
Sp(2) retains the rank-one labels `11`, `2` and `cuspidal` in `RowNames`
and exposes their partitions in `RowPartitions`. Columns distinguish the
rational forms of each Jordan type. For instance, the two columns above
type (4) in Sp(4) have opposite values in the example. `Classes` gives
the geometric and component class indices in column order.

The calculation enumerates signed cycle types and Springer symbols for
the requested rank. The number of local systems and the cost of exact
block elimination grow rapidly with rank.

## Coxeter conventions

Generators and permutation indices are zero based. Words act on roots from left
to right: in `a * b`, apply `a` then `b`. Roots are ordered by increasing height,
then decreasing lexicographic coordinates, followed by their negatives. Reduced
words are lexicographically smallest. Elements compare equal only within the
same `CoxeterGroup` instance. Families use CHEVIE's Cartan conventions, including
the B/C bond at nodes 0 and 1.

`EnumerateElements()` is intended for small groups and rejects orders above its
default limit of 100,000 before enumeration; pass an explicit `maxElements` to
change that bound. Group construction generates roots, not all group elements.
Infinite and non-crystallographic types, full root data and isogenies, reflection
subgroups, full character tables, Hecke tables, and other unipotent data remain unimplemented.

See [VERIFICATION.md](VERIFICATION.md) for exact reference comparisons and how to
repeat them using an external CHEVIE installation.

Credits: Elad Zelingher for the TypeScript/Python reference and authorization to
reuse his own contributions; Meinolf Geck for PyCox; Meinolf Geck, Gerhard Hiss,
Frank Lübeck, Gunter Malle, Götz Pfeiffer, and Jean Michel for CHEVIE.
[PROVENANCE.md](PROVENANCE.md) records the reuse boundary and upstream notices.
