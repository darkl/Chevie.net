# Chevie.Net

Exact arithmetic, finite crystallographic Coxeter groups, GL and GU Green
functions, and unipotent character values for GL in C#. Requires the .NET 10 SDK.

```sh
bash eng/verify.sh
# In a consuming project, use the package produced by verification:
dotnet add package Chevie.Net --version 0.1.0-alpha.6 --source /absolute/path/to/Chevie.Net/artifacts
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
| Unipotent characters | Symbolic values on unipotent classes of split GL(n, q) |

## Unipotent character values for GL

```csharp
using Chevie;

var characters = UnipotentValues.GL(3);
Console.WriteLine(characters[1, 0]);             // q^2 + q
Console.WriteLine(characters[1, 1]);             // q
Console.WriteLine(characters[1, 1].Evaluate(3)); // 3
```

Rows index irreducible unipotent characters from Steinberg to trivial.
Columns index unipotent Jordan types, starting with the identity. In the
example, the character indexed by (2, 1) has degree q² + q and takes the
value q on the class of type (2, 1). The common `UnipotentClassTable`
base exposes the same partition labels, class sizes and zero-based
indexing as the Green tables. Both GL computations use the same
Lusztig–Shoji factorization. The character values are its factor X,
before the Weyl character transform used for Green functions.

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
multi-digit part uses parentheses, so (10, 1) has row label `101` and
column label `(10,1)`.

The computation uses the type A Weyl group of rank n − 1 and exact polynomial
arithmetic. It builds the entire table, with one row and one column per
partition of n. Time and memory grow quickly with the number of partitions.
The package-only [QuickStart](examples/QuickStart/Program.cs) runs as part
of `bash eng/verify.sh`.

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
