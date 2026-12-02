# Chevie.Net

Exact arithmetic and finite crystallographic Coxeter groups in C#. Requires the
.NET 10 SDK. This is the foundation of a modern CHEVIE implementation.

```sh
bash eng/verify.sh
# In a consuming project, use the package produced by verification:
dotnet add package Chevie.Net --version 0.1.0-alpha.3 --source /absolute/path/to/Chevie.Net/artifacts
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
subgroups, character/Hecke tables, and unipotent data remain unimplemented.

See [VERIFICATION.md](VERIFICATION.md) for exact reference comparisons and how to
repeat them using an external CHEVIE installation.

Credits: Elad Zelingher for the TypeScript/Python reference and authorization to
reuse his own contributions; Meinolf Geck for PyCox; Meinolf Geck, Gerhard Hiss,
Frank Lübeck, Gunter Malle, Götz Pfeiffer, and Jean Michel for CHEVIE.
[PROVENANCE.md](PROVENANCE.md) records the reuse boundary and upstream notices.
