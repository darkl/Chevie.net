# Chevie.Net

Chevie.Net provides exact arithmetic, finite crystallographic Coxeter
groups, rational Jordan classes for [GL](#rational-jordan-classes-for-gl),
[GU](#rational-jordan-classes-for-gu), [Sp](#rational-jordan-classes-for-sp) and
[GSp in odd characteristic](#gsp-fixed-multiplier-jordan-catalogs),
and symbolic tables on unipotent classes in C#. Building and running the
examples requires the .NET 10 SDK.

```sh
bash eng/verify.sh
# In a consuming project, install the package produced by verification.
dotnet add package Chevie.Net --version 0.1.0-alpha.119 --source /absolute/path/to/Chevie.Net/artifacts
```

The verification script tests both the source project and a freshly installed
NuGet package, then runs the package-only examples. It runs serially and is also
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

## Selecting ordinary families

The [ordinary coverage table](#ordinary-character-coverage) lists the supported
families and field domains. The characteristic-two symplectic APIs share
their coefficient engine, with these default marked inputs:

| Factory at rank n | Class turns | Character exponents | Family multiplicity relative to Sp |
| --- | --- | --- | --- |
| [SpCharacteristicTwo](#characteristic-two-sp-ordinary-values) | x1, x2, … | k1, k2, … | Unchanged |
| [GSpCharacteristicTwo](#characteristic-two-gsp-multipliers-and-values) | mu, x1, x2, … | k1, k2, …, omega | Multiplied by q−1 |
| [PSpCharacteristicTwo](#characteristic-two-symplectic-quotients) | x1, x2, … | k1, k2, … | Unchanged |
| [PGSpCharacteristicTwo](#characteristic-two-symplectic-quotients) | mu, x1, x2, … | k1, k2, … | Unchanged |

All four take rank n; their class catalogs take vector dimension 2n.
GSp class-catalog counts are per fixed multiplier; its selector counts
all multipliers. PGSp validates the original lift and divides by the
unique multiplier root. PSp uses the multiplier-one chart. The quotient
selectors fix omega to zero, and their IDs remain distinct even when
their rational groups identify. Named inputs are copied for immutable
replay and matched case-sensitively.

### GL and GU family pages

Use `OrdinaryCharacterSelector.GL(n)` or `OrdinaryCharacterSelector.GU(n)`
for positive dimension n. Both catalogs work before choosing a field.
The first GL(2) pair uses two distinct linear characters and two distinct
nonzero rational eigenvalues. The two terms match these inputs in opposite
orders.

```csharp
using Chevie;

var picker = OrdinaryCharacterSelector.GL(2);
var row = picker.Characters(limit: 1).Items[0];
var column = picker.Classes(limit: 1).Items[0];
var expression = picker.Expression(row.Id, column.Id);
Console.WriteLine(column.Label);
Console.WriteLine($"{row.Factors[0].Character}({expression.Terms[0].Arguments[0][0].Orbit})");
Console.WriteLine($"{expression.Terms.Count} terms, {picker.Multiplicity(row.Id, 5)} characters at q = 5");
// 1:[1] | 1:[1]
// k1(x1)
// 2 terms, 6 characters at q = 5
```

Each slot records an orbit length and a partition. The row partition labels
a character of a dual factor. The column partition gives Jordan block sizes.
The `Factors` and `Class.Primary` lists give the ordered inputs, named
`k1`, `k2`, … and `x1`, `x2`, … respectively. GU uses the action
x ↦ x^(−q), including the norm-one constraint for odd periods.

`Capacities` compares the required orbits of each length with their
polynomial supply. The first GL(2) row needs two of the q − 1 available
orbits and has multiplicity (q − 1)(q − 2)/2. `Multiplicity(id, q)` counts
the family at any prime power. Individual inputs must still
satisfy the orbit conditions on the expression and its class.

Pages default to 32 items. Pass `NextOffset` as the next zero-based
`offset` until it is null. The selector retains the visited prefix and
one extra profile. IDs can be replayed on the same side, form, dimension
and catalog version. `Expression` returns the existing
[GL](#ordinary-irreducible-characters-on-a-supplied-gl-class) or
[GU](#ordinary-irreducible-characters-on-a-supplied-gu-class) symbolic
expression with its full ordered terms. The factory's `maximumTerms`
bounds the expansion independently of page size and defaults to 100,000.

### Paging symbolic terms

`ExpressionPage` takes two family IDs and a zero-based term offset.
Here each term pairs five distinct linear characters with five distinct
eigenvalues. The 120 permutations appear in four pages.

```csharp
using Chevie;

var picker = OrdinaryCharacterSelector.GU(5);
var r = picker.Characters(limit: 1).Items[0];
var c = picker.Classes(limit: 1).Items[0];
var sizes = new List<int>();
int? offset = 0;
while (offset is int start)
{
    var page = picker.ExpressionPage(r.Id, c.Id, offset: start);
    sizes.Add(page.Terms.Items.Count);
    offset = page.Terms.NextOffset;
}
Console.WriteLine(string.Join(", ", sizes));
// 32, 32, 32, 24
```

GL and GU return a single term page. For [determinant expressions](#determinant-character-expressions)
each member of `Cases` has its own `Terms` page with the same requested
offset and limit. The field branch, central factor, class mark and
constituent index remain available even on an empty page. Continue with
the same IDs and marks. Reopening the same catalog also accepts these IDs.

The selector prepares the whole sum within `maximumTerms` and retains
the last expansion for repeat visits. The page limit controls how many
terms are returned. A smaller page leaves the expansion budget unchanged.
`Specialize` always evaluates the entire expression.

### Field counts and determinant branches

Counting accepts arbitrary-precision prime powers, including fields whose
characteristic exceeds the limit for marked character evaluation. The
selector checks each orbit supply before evaluating the family count.
It returns zero for insufficient supply and rejects a non-prime-power
size. Counts use rational polynomials and require no cyclotomic field.

```csharp
using Chevie;
using System.Numerics;

var gl = OrdinaryCharacterSelector.GL(2);
var first = gl.Characters(limit: 1).Items[0];
var q = BigInteger.One << 127;
Console.WriteLine(gl.Multiplicity(first.Id, q) == (q - 1) * (q - 2) / 2);
var branches = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SU, 7);
Console.WriteLine(string.Join(", ", branches.Select(b => b.FieldIndex)));
Console.WriteLine(branches.Single(b => b.Admits(13)).FieldIndex);
// True
// 1, 2, 14
// 14
```

For SL, PSL and PGL the index is gcd(2n, q − 1). For SU, PSU and PGU
it is gcd(2n, q + 1). An odd index forces characteristic two. In SU(7),
powers of two never equal −1 modulo seven, so index 7 is absent.
PSL and PSU use the special group's lift. PGL and PGU use the full
rational adjoint group with kernel order n.

For an explicit central quotient, call `TypeABranches(form, dimension,
kernelOrder, kernelCoordinates, frobenius)`. The last two arguments
are optional. The kernel order m must divide n. The integral matrix M
acts on the attachment column b and must have order at most 1024.
The order of M b − ε b modulo m is `RequiredPrimePart`, with ε = 1
for linear and −1 for unitary. A nontrivial prime power forces its
prime characteristic.

For prime candidates at or above 318665857834031151167461, exact
validation can require lengthy trial division. A large extension of a
small prime can be much cheaper to validate than a large prime field.

### Determinant family catalogs

Pass a branch to `OrdinaryCharacterSelector.TypeA` to page through the
characters and classes separately. In PSL(2, 5), a scalar stabilizer of
order two gives two distinct degree-three constituents. Each has
multiplicity one. The class with the same stabilizer has size 15.

```csharp
using Chevie;

var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.PSL, 2)
    .Single(b => b.Admits(5));
var catalog = OrdinaryCharacterSelector.TypeA(branch);
foreach (var row in catalog.Characters().Items.Where(r => r.ScalarOrder == 2))
    Console.WriteLine($"{row.Index} of {row.Order}, degree {row.Degree.Evaluate(5)}, count {catalog.Multiplicity(row.Id, 5)}");
var column = catalog.Classes().Items.Single(c => c.Stabilizer == 2);
Console.WriteLine(catalog.GroupOrder.Evaluate(5) / column.CentralizerOrder.Evaluate(5));
// 0 of 2, degree 3, count 1
// 1 of 2, degree 3, count 1
// 15
```

The family series records the exact scalar stabilizer order h of the
decorated GL or GU lift. A slot `e:[λ]@r` represents an orbit of period e
after compression by h. Its cyclic start k satisfies k ≡ r modulo h.
Copy i has exponent `Slope × k + i × Stride` at the chosen q.
`Permutation` describes translation by 1/h on the expanded Frobenius
positions. Row marks give the constituent index in Whittaker order.
Class marks give the obstruction coset and determinant power relative
to the fixed cut.

Use `Multiplicity(id, q)` to count actual members at a prime power
on the selected branch. Sufficient orbit capacity alone does not
guarantee a positive count. The determinant condition and the exact
stabilizer can exclude all assignments. For PSL and PSU the count
also identifies scalar lifts in the projective image. Family IDs
include the branch and side. Use the supplied-lift APIs below for
individual character values.

### Marked determinant representatives

Call `At(q)` on the selected branch's catalog. In PGL(2, 3) a lift with
eigenvalues 1 and −1 has determinant −1. The correcting scalar has phase
1/4, so its square cancels that determinant. The class lies outside
the image of SL(2, 3).

```csharp
using Chevie;

var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.PGL, 2)
    .Single(b => b.Admits(3));
var field = OrdinaryCharacterSelector.TypeA(branch).At(3);
DeterminantPrimary[] lift = [new(1, 0, 1), new(1, 1, 1)];
var c = field.ReduceClass(lift, new Rational(1, 4));
Console.WriteLine($"Obstruction {c.Family.Obstruction}, class size {c.ClassSize}");
Console.WriteLine(field.Class(c.Family.Id, c.Starts).Key == c.Key);
Console.WriteLine(string.Join(", ", field.Characters().Select(r => r.Degree).Order()));
// Obstruction 1, class size 6
// True
// 1, 1, 2, 3, 3
```

| Input | Method | Normalization |
| --- | --- | --- |
| Family ID and compressed starts | `Character`, `Class` | Check the orbit periods, disjointness, residue and exact scalar stabilizer. Keep the least starts under the permitted translations. |
| Full dual lift | `ReduceCharacter` | Reduce the torus weight and its scalar correction together. The constituent index uses Whittaker order. |
| Full class lift | `ReduceClass` | Check the correcting scalar and central point, then add the origin power to the relative mark modulo the mark count. |
| Optional family ID | `Characters`, `Classes` | Enumerate distinct representatives in family order. Each key is local to the field, group and side. |

A `DeterminantPrimary` takes the signed Frobenius period d, cyclic
exponent k and decreasing partition. Its phase is
ε^(d−1) k / (q^d − ε^d) in turns. On a central presentation with
attachment b and action M, the point t for a class lift with scalar ξ
satisfies (qM − I)t = (1 − εq)bξ modulo integral coordinates. Use
`TorusPoint(obstruction, digits)` to convert Smith digits to that
basis. The dual weight reduction uses the inverse transpose of the
point basis. PSL and PSU require extension zero and identify central
translates of a special class.

Direct selection uses arbitrary-precision arithmetic. Full enumeration
visits cyclic starts and central digits and can be expensive even at
small ranks. Use `Multiplicity` when only a count is needed. Reducing a
full lift searches the symbolic family prefix for its profile and mark.

### Determinant character expressions

Use `Expression` with the two family IDs to select a symbolic sum before
choosing a field. If you already have marked lifts, reduce them first
to obtain the IDs. In SL(2, 3) the principal series induced from the
two distinct linear characters splits into two constituents. At the
regular unipotent origin the first has value (1 + i√3)/2.

```csharp
using Chevie;

var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SL, 2)
    .Single(b => b.Admits(3));
var picker = OrdinaryCharacterSelector.TypeA(branch);
var field = picker.At(3);
var r = field.ReduceCharacter([new(1, 0, 1), new(1, 1, 1)], index: 0);
var c = field.ReduceClass([new(1, 0, 2)], 0);
var expression = picker.Expression(r.Family.Id, c.Family.Id);
var v = expression.Specialize(r, c);
Console.WriteLine(v.Degree);
Console.WriteLine(v.Constant.RationalValue);
Console.WriteLine(v.RadicalCoefficient == Cyclotomic.RootOfUnity(4) * new Rational(1, 2));
Console.WriteLine(v.Radicand);
// 2
// 1/2
// True
// 3
```

The character ID fixes the Whittaker index. The class ID fixes the
obstruction and determinant mark. The Fourier weights use the class mark
plus `originPower` minus the index. Supply any origin change once, either
when reducing the class or when building the expression. In a quotient,
`Stride` selects the appropriate power of the full translation generator.
The full permutation is checked against the marked row at specialization.

| Member | Result |
| --- | --- |
| `Cases` | Symbolic sums in divisor order. A quadratic Gauss factor can separate q = pᶠ by p and f modulo four. The absolute-trace scale defaults to square class +1. |
| `CentralPhase(r, c)` | Common phase w·t + sξ in turns modulo one, including the correcting scalar on nonlifting classes. |
| `PolynomialValue(r, c)` | Resolves the signed norm arguments and central phase. Key k in `Coefficients` gives the coefficient of q^(k/2). |
| `Specialize(r, c)` | Degree and exact value A + B√d. The radicand is one when B vanishes and the prime characteristic otherwise. |

For a single value from compressed starts, call
`picker.Specialize(r.Family.Id, c.Family.Id, 3, r.Starts, c.Starts)`
in the example above. Supply `DeterminantCentralCoordinates` for a
central weight, scalar extension or torus point. Use either rational
`Torus` turns or integral Smith `Digits`. Omitting both selects the
zero digits in the class obstruction coset.

The same API covers SL, SU, PSL, PSU, PGL, PGU and explicit central
presentations. Both representatives must match the selected families
and use the same field. The default expansion limit is 100,000 terms.
Field arithmetic uses `BigInteger`. Reduced phase orders and common
cyclotomic conductors must fit `Int32` and can require substantial memory.

### Exact GL and GU values

In GU(3, 3) the degree-three norm-one torus has order 28. Its generator
has phase 1/28 of a turn, or 26/728 in the ambient multiplicative group.
The three conjugates under multiplication by −3 have numerators 1, 25
and 9 modulo 28. The character with exponent 1 has degree 32.

```csharp
using Chevie;

var gu = OrdinaryCharacterSelector.GU(3);
var row = gu.Characters().Items.Single(r => r.Label == "3:[1]");
var column = gu.Classes().Items.Single(c => c.Label == "3:[1]");
var point = new Dictionary<string, Rational> { ["x1"] = new Rational(1, 28) };
var result = gu.Specialize(row.Id, column.Id, 3, point, [1]);
var z = Cyclotomic.RootOfUnity(28);
Console.WriteLine(result.Degree);
Console.WriteLine(result.Value == -(z + z.Pow(25) + z.Pow(9)));
// 32
// True
```

The selector takes the exact class names and an exponent for each row
factor in order. For an existing `GLCharacterExpression` or
`GUCharacterExpression`, call `Specialize(fieldSize, phases, exponents)`
with phases in `Class.Primary` order. Both routes check full, disjoint
orbits separately on each side, including for an empty sum. In this
example 7/28 has period one and belongs to the scalar class `1:[1,1,1]`.
Exponent 7 also has period one and cannot label the degree-three row.

The result retains the symbolic term order. Each `Contribution` is the
signed coefficient evaluated at q times the cyclotomic `Theta`. The
characteristic must be at most 2⁵³ − 1. Larger extension sizes are
accepted as `BigInteger`. Reduced phase orders and common cyclotomic
conductors must fit `Int32`. Dense polynomial arithmetic can be costly
well below that bound.

### Reciprocal orbit catalogs

For odd q, `OrdinaryCharacterSelector.Sp(n)` and
`OrdinaryCharacterSelector.SOOdd(n)` list families for Sp(2n, q) and
SO(2n + 1, q). Each free orbit has a trace y = x + x⁻¹ of exact
degree d. The sign ε records whether the two roots of X² − yX + 1
split over the trace field (+1) or are exchanged (−1). The mark lies
in the cyclic group of order qᵈ − ε. Its orbit under Frobenius and
inversion must have size 2d and be disjoint from the other orbits.

The first Sp(2) family is the split principal series. At q = 7, a
generator of the split torus gives the sum ζ₆ + ζ₆⁻¹.

```csharp
using Chevie;

var sp = OrdinaryCharacterSelector.Sp(1);
var row = sp.Characters(limit: 1).Items.Single();
var column = sp.Classes(limit: 1).Items.Single();
Console.WriteLine(column.Label);
Console.WriteLine(sp.Multiplicity(column.Id, 7));
var point = new Dictionary<string, Rational> { ["x1"] = new(1, 6) };
var (degree, value) = sp.Specialize(row.Id, column.Id, 7, point, [1]);
Console.WriteLine($"degree {degree}, value {value.Constant}");
// +1[1]
// 2
// degree 8, value 1
```

`Orbits` lists free marks in input order. Class `TracePairs` gives the
two formal summands for each trace. `ValidateOrbits` accepts turns in
that order. For a dual exponent k use the turn k/(qᵈ − ε).
`Capacities` compares demand with the number of distinct trace
polynomials of each degree and sign. `Multiplicity` accounts for the
permutations of equal partitions. The selector evaluates this count
at arbitrary-precision odd prime powers and returns zero when the
supply is insufficient. IDs and page order are independent of q.

`Blocks` records rational classes on the fixed spaces. In odd SO the
+1 space has a discriminant sign, and a present −1 space has a Witt
sign. A fused very-even class retains both connected labels. The
centralizer order includes the rational component stabilizer.

For Sp, `Expression(row.Id, column.Id)` returns the degree and either
the `Levi` expansion or the `Orthogonal` branches. The second case
retains the ordered dual −1 symbol. `Specialize` uses named class turns
and ordered dual exponents, with the existing [Sp limits](#exact-sp-character-values).

### Spin and GSpin orbit profiles

For odd q, `SpinOrbitCatalog` lists the Frobenius orbits of
{y, −y, μ/y, −μ/y} used in Spin and GSpin parameters. Supply the
**remaining rank** after removing the fixed factors with y² = μ.
Rank zero is allowed. `OppositeSize` reserves rank for y² = −μ.
The other coordinates retain both partitions and their order.

`Dual` takes covering sign +1 or −1, giving multiplier turn 0 or
1/(q−1). `Vector` uses μ = 1 and records the quadratic character of
each primary. The field branch is q modulo eight, one of 1, 3, 5 or 7.

```csharp
using Chevie;

var catalog = SpinOrbitCatalog.Dual(rank: 2, qMod8: 1, coveringSign: -1);
var family = catalog.Families.Single(f => f.Label == "U1*[1|1]");
var point = catalog.Family(family.Id).Representative(9, [1]);
Console.WriteLine(family.Count(9));   // 2
Console.WriteLine(point.Multiplier); // 1/8
Console.WriteLine(point.Phases[0]);  // 13/80

var vector = SpinOrbitCatalog.Vector(rank: 1, qMod8: 7);
var split = vector.Families.Single(f => f.Label == "GL1[1|]");
Console.WriteLine(split.Representatives(7).Single().Phases[0]); // 1/3
```

In `U1*[1|1]`, U takes the multiplier reciprocal and the star negates
the return. At q = 9 the marked turn is (1 + 1/2 + 1/8)/(9 + 1).
In the vector example negation exchanges square classes. The least
start on the square side is 1/3, even though the full orbit contains 1/6.

Use `Page` to read profiles in order. `Family(id)` replays a profile
within its rank, field branch, side and covering sign. `Available`
computes a primitive supply directly for any positive period.
`Multiplicity` is a polynomial in q with rational coefficients.
`Count(q)` checks each supply before multiplying the binomial counts.
The residues must increase within each pool, including when adjacent
slots have different partitions. `Representative` checks supplied
residues directly. `Representatives` streams them in canonical order.

Counts accept arbitrary-precision prime powers. Marked tuples require
characteristic at most 2⁵³ − 1. The [package example](examples/SpinOrbits/Program.cs)
uses both routes.

### Spin vector projections and lift fibers

The algebraic double cover Spin → SO has rational image Ω, the
kernel of the spinor norm. An SO class in Ω can split under Ω
conjugacy. Above it, the two lifts of one element can be conjugate.
`LiftFiber()` resolves both questions for a single proper vector class.

```csharp
using Chevie;

var v = new SpinVectorClass(3, [new SpinFixedPrimary(1, [5, 1], [1, 1])]);
var fiber = v.LiftFiber();
Console.WriteLine(fiber.OmegaClassCount);              // 2
Console.WriteLine(fiber.Representatives.Count);        // 4
Console.WriteLine(fiber.CentralizerOrder.Evaluate(3)); // 108

var outside = new SpinProjectionCatalog(3, qMod8: 1, spinorNorm: -1);
var family = outside.Families.Single(f => f.Orbits.Label == "GL1[1|]");
var point = outside.Family(family.Id).Representative(9, [1]);
Console.WriteLine(point.Projection.SpinorNorm); // -1
Console.WriteLine(point.FreePhases.Single());   // 1/8
```

The [package example](examples/SpinProjections/Program.cs) starts with
a six-dimensional fixed space over F₃. Supply one Cayley determinant
sign per distinct odd chain length, longest first. Each even length
has even multiplicity. Choose `SOOrientation.Even` or `Odd` exactly
when neither fixed space has an odd chain. `SpinClassMarks` records
the transporter's spinor norm and the covering sign, in that order.
`ClassIndex` identifies pairs differing by a member of `Stabilizer`.

`SpinProjectionCatalog` takes a vector dimension ≥ 3, q modulo eight
and a Witt sign (+1 in odd dimension, ±1 in even dimension).
Omit `spinorNorm` for ordered Spin reference projections, which
compare opposite labels when a rational volume element exists. Use
+1 to retain every SO class inside Ω or −1 for those outside Ω.
The second example replays a nonsquare class over F₉. Calling
`LiftFiber()` on that class would throw.

`Orbits.Count(q)` counts the free assignments in each profile.
`Representative` expands their canonical starts into signed primary
order. For a supplied class, `Specialize` checks full reciprocal
orbits, disjointness and quadratic marks at the given turns.
Without turns, the formulas assume that the declared orbits exist.
For central translations between vector projections, use the
[finite image catalog](#spin-center-and-finite-images).

### Spin center and finite images

`SpinClassFusion` follows the ordered lift marks over g and −g. The
covering involution z changes the lift sign. In dimension 2n with
square determinant, the rational center also contains V₀ and V₁ = zV₀.
Applying V₀ twice gives zⁿ. The [example](examples/SpinFusion/Program.cs)
starts in dimension six, where V₀ has order four.

```csharp
using Chevie;

var v = new SpinVectorClass(3, [new SpinFixedPrimary(1, [5, 1], [1, 1])]);
var fusion = new SpinClassFusion(v);
var next = fusion.Translate(new SpinFusionMarks(0, 1, 1), SpinCentralElement.V0);
Console.WriteLine(fusion.Translate(next, SpinCentralElement.V0).Lift); // -1
var image = fusion.Branches.Single().ProjectiveOmega;
Console.WriteLine(image.Orbits.Count);                  // 2
Console.WriteLine(image.CentralizerOrder.Evaluate(3)); // 27

var catalog = new SpinClassCatalog(4, qMod8: 3, image: SpinImage.ProjectiveOmega);
var first = catalog.Page(limit: 1).Items.Single();
Console.WriteLine(catalog.Family(first.Id).Representative(3).ClassSize); // 3
Console.WriteLine(catalog.ClassNumber.Evaluate(3));                     // 16
```

For free primaries, `Specialize(q, eigenvalues)` takes exact turns
keyed by x1, x2, … or by the supplied names. A name can label both
sides of a negated pair. `Matches` tests negation against each
allowed Frobenius conjugate or inverse. The total number of reversed
planes modulo four and the proper orientation determine the fixed
branch. The other branch keeps the two SO classes separate.
`OppositeLiftSign` converts the transported lift to the section
defined by reduced turns. A change of reference supplied through
`comparison` acts separately on the transporter and covering signs.

`SpinClassCatalog` uses the same dimension, Witt and residue conventions
as `SpinProjectionCatalog`. Choose Spin, Ω, PΩ or a finite half-spin
image with `SpinImage`. PΩ divides Spin by its entire rational center.
The two half-spin images require split dimension divisible by four
and at least eight. Their indices η name the weight lattices. The
killed volume has index ρ = η + dimension/4 modulo two.
These images precede diagonal fusion and the nonlifting coset in the
full rational half-spin groups.

`Page` and `Family(id)` use native class IDs scoped to the image.
`Representative` checks one tuple of canonical residues and returns
the lift in its own frame. `Classes(q)` streams all marked classes,
while `ClassNumber` sums the symbolic multiplicities across the
catalog. For a kernel K, the image centralizer order is the Spin
centralizer order times the class stabilizer size divided by |K|.

### Spin character spectra and central descent

`SpinCharacterCatalog` gives ordinary irreducible labels, degrees
and central characters for the [same finite images](#spin-center-and-finite-images).
In the [package example](examples/SpinCharacters/Program.cs), seven
characters of Spin₃(9) descend to PΩ₃(9). In the half-spin example
the two starts in a GL₁(q²) slot require opposite proper frames.
Both rows kill V₁.

```csharp
using Chevie;

var spin = new SpinCharacterCatalog(3, qMod8: 1);
var first = spin.Page(limit: 1).Items.Single();
var row = spin.Family(first.Id).Representative(9);
Console.WriteLine($"{row.Degree} {row.CoveringSign} {row.Mark.Spinor}"); // 5 1 1
Console.WriteLine(spin.Rows(9).Count(r => r.ProjectiveOmega));          // 7

var image = new SpinCharacterCatalog(8, qMod8: 1, image: SpinImage.HalfSpinImage1);
var family = image.Families.First(f => f.Sources.Count == 2 &&
    f.Sources[0].Exceptional.SequenceEqual([1, 1]) &&
    f.Orbits.Coordinates is [{ Pool: { Degree: 2, Sign: 1 }, First: [1] }]);
var a = family.Representative(9, [2]);
var b = family.Representative(9, [3]);
Console.WriteLine($"{a.Source.Orientation} {b.Source.Orientation}"); // -1 1
Console.WriteLine($"{a.Volumes[0]} {a.Volumes[1]}");                 // -1 1
```

`Page` and `Family(id)` use the native selector order. Each entry
represents one ordered member. `Degree` and `Multiplicity` are exact
polynomials in q. `Count(q)` checks the primitive supplies using
arbitrary-precision integers. Vector rows in PΩ and the half-spin
images use quadratically marked pools. For complementary faithful
frames, `Representative` selects the unique frame satisfying the
volume condition on the supplied starts. The two frames contribute
one family count.

`Spectra` exposes the underlying packets before this refinement.
`Orbits.Multiplicity` there counts starts before the `Eligibility`
test. `Descent(image)` gives the covering and volume conditions for
another kernel. Where V₀ is rational, its scalar is i raised to
`Volume.Exponent(residues)`. V₁ acts by that scalar times the
covering sign. `Rows(q)` streams spectra, canonical starts and members
in that order. Marked points require characteristic at most 2⁵³ − 1.

Each restriction retains its component choice. Paired rows retain
their ordered pair number and spinor sign. Input names start at k1,
while paired block names start at k0. On an unequal
nonsquare type D return, `Specialize` leaves the diagonal action
unmarked unless given a comparison bit. The ordinary selector uses
`OrderedCocycle` for this comparison.

### Spin vector character values

[This example](examples/SpinVectorValues/Program.cs) evaluates an
elliptic row of Spin₃(9). The class start 2 selects an element of
order five in the torus of order ten. The two terms give the negative
sum of a fifth root of unity and its inverse.

```csharp
using Chevie;

var spin = OrdinaryCharacterSelector.Spin(3, qMod8: 1);
var row = spin.Page(3, 1).Items.Single();             // U1[1|]
var column = spin.Classes.Page(6, 1).Items.Single();  // U1[1|], positive lift
var e = spin.Expression(row.Id, column.Id);
var point = e.Representative(9, character: [1], classCoordinates: [2]);
var value = spin.Specialize(point);
var z = Cyclotomic.RootOfUnity(5);
Console.WriteLine($"{value.Degree} {e.Terms.Count}"); // 8 2
Console.WriteLine(value.Value == -(z + z.Pow(4)));   // True
```

Use `row.Sources[0].Kind == SpinCharacterKind.Vector` to select
individual restrictions from SO. This works for Spin, Ω, PΩ and the
two finite half-spin images in the catalog. Each image uses its own
IDs and canonical starts. A positive covering sign alone also occurs
in paired packets. Values for paired and faithful rows and the extra
coset of rational half-spin points remain outside this evaluator.

`SourceTerms` retains the SO determinant products and quadratic signs.
`Terms` substitutes the affine character weights in the same order.
A power with a coordinate uses the corresponding zero-based row
start. A power without a coordinate is fixed. The class starts refer
to the reference projection even when the chosen lift projects to
its negative. The letter i has turn 1/4.

The proper orientation fixes the even-dimensional SO labels. In odd
dimension, `MinusOneChoices` lists the connected labels of the negative
space. The default is the first label. Supply `minusOneLabel` to keep
the other very-even choice on replay. Both choices give the same
SO trace in this case.

`ExpressionPage` reads consecutive terms using `Terms.NextOffset`.
The default expansion budget of 100,000 applies to the complete SO
calculation. `Specialize` checks both tuples even for an empty sum.
`Polynomial` retains formal q after resolving the phases, and `Value`
evaluates q as well. Each reduced cyclotomic conductor must fit Int32.

### GSp fixed-multiplier Jordan catalogs

For odd q, `GSpClassCatalog(2 * n)` lists rational Jordan families
at **one fixed multiplier** μ. Select `MultiplierSquareClass.Square`
or `Nonsquare`. A square multiplier has rooted eigenspaces +ρ and
−ρ in F_q. A nonsquare multiplier has one Frobenius-exchanged pair
over F_(q²); its rank is measured on one eigenspace.

`ClassTypes` is lazy and includes profiles whose multiplicity vanishes
at small fields. `Specialize(q)` retains the realizable families with
exact `BigInteger` multiplicities, and `ClassCount(q)` sums them.
The counts do not include the other q−2 multipliers.

```csharp
using Chevie;

var square = new GSpClassCatalog(6);
var nonsquare = new GSpClassCatalog(6, MultiplierSquareClass.Nonsquare);
Console.WriteLine(square.ClassCount(3));
Console.WriteLine(nonsquare.ClassCount(3));
Console.WriteLine(nonsquare.ClassCount(9));

var catalog = new GSpClassCatalog(4);
var aligned = catalog.ClassInfo([],
    new GSpSelfDualBlock(GSpRoot.Plus, 1, "2(11)"),
    new GSpSelfDualBlock(GSpRoot.Minus, 1, "2(11)"));
var opposite = catalog.ClassInfo([],
    new GSpSelfDualBlock(GSpRoot.Plus, 1, "2(11)"),
    new GSpSelfDualBlock(GSpRoot.Minus, 1, "2(2)"));
Console.WriteLine(aligned.TypeName != opposite.TypeName);
Console.WriteLine(string.Join(" / ", aligned.SimilitudeOrbit.Select(labels => string.Join(", ", labels))));
Console.WriteLine(aligned.ClassSize.Evaluate(3));
// 93
// 45
// 837
// True
// 2(11), 2(11) / 2(2), 2(2)
// 2880
```

`ClassInfo(primary, selfDual)` validates and normalizes supplied
`SpPrimary` decorations and `GSpSelfDualBlock` labels. Repeated
equal primary decorations require distinct trace polynomials.
`OrbitCapacities` and `ClassMultiplicity` give their exact existence
conditions and coefficients in q. All factors share the catalog's
multiplier and one square-root orientation.

The two relative-sign classes in the example remain distinct.
`SimilitudeOrbit` applies one common nonsquare similitude to all
rational labels together. On an exchanged return factor that action
is trivial, so both regular Sp labels over F_(q²) remain separate.
`CentralizerOrder` includes the multiplier image; `ClassSize` is
the size of one rational GSp class.

A formal `GSpMultiplier("mu")` is the default. `One` and `MinusOne`
are available as constants; the latter checks q modulo four.
`GSpTraceOrbit` records the containing field and the norm to degree d
equal to μ in the nonsplit case. Its `TracePair()` gives x and the
formal product μ/x using the shared exact power representation.
These declarations do not choose finite-field coordinates.

The catalog works at arbitrary rank over odd prime powers. Exact
ordered fixtures cover every profile in ranks 1–3, counts in rank 4,
and mixed profiles in rank 8, including nonprime fields. The
[package-only example](examples/GSpClasses/Program.cs) is runnable after
building the package. The [ordinary character catalog](#gsp-ordinary-character-catalogs)
supplies dual families and degrees; value localization remains a subsequent layer.

### GSp ordinary character catalogs

`OrdinaryCharacterSelector.GSp(n, qMod4)` opens the actual ordinary
irreducible families of GSp(2n, q) in odd characteristic. Choose the
field residue 1 or 3 modulo four. The standalone
`GSpCharacterCatalog(2 * n, qMod4)` uses the vector dimension.
Both expose native character pages and exact replay IDs.

Each family records `PositiveSymbol`, `NegativeSymbol`, the negative
Witt form and degeneracy, free determinant orbits, and `Inputs`.
The final input is the multiplier character `omega`.
`TwistStabilizer` counts multiplier twists fixing the row. Its value
is two for a nondegenerate negative symbol and one otherwise. Thus
omega has modulus (q−1)/2 or q−1, respectively. The two ordered Sp
constituents of a split restriction belong to one GSp family.

```csharp
using Chevie;

var gl2 = OrdinaryCharacterSelector.GSp(1, qMod4: 3);
var first = gl2.Characters(limit: 2).Items;
gl2.ValidateParameters(first[1].Id, 7, [1, 0]);
Console.WriteLine(first[0].Degree.Evaluate(7));
Console.WriteLine(gl2.Multiplicity(first[0].Id, 7));
Console.WriteLine(first[1].MultiplierPowers[0]);

var plane = gl2.Characters().Items.Last();
Console.WriteLine(plane.TwistStabilizer);
Console.WriteLine(plane.Inputs.Single().Modulus.Evaluate(7));

var gsp4 = OrdinaryCharacterSelector.GSp(2, qMod4: 3);
var fork = gsp4.Characters(limit: 1000).Items.Single(row =>
    row.NegativeSymbol?.Rank == 2 && row.NegativeIsDegenerate);
Console.WriteLine(gsp4.CharacterCount(3));
Console.WriteLine(fork.TwistStabilizer);
Console.WriteLine(fork.Degree);
// 8
// 12
// 1
// 2
// 3
// 38
// 1
// q^3 + q
```

`Degree` is the positive ordinary degree as an exact rational
polynomial in q. `Multiplicity` counts members of the family,
including free-orbit assignments and multiplier twists.
`CharacterCount(q)` sums all families. It agrees with (q−1)/2 times
the sum of the two [fixed-multiplier class counts](#gsp-fixed-multiplier-jordan-catalogs).
Count comparisons include the nonprime fields 9, 25 and 27.

The free coordinates and omega form a coupled character group.
For a unitary primary of size m, raising its generator to q^d+1
gives omega^m; `MultiplierPowers` records m. The scalar-center
exponent is `ScalarOffset + ScalarWeights · k + 2b`, where b is
the omega exponent. Preserve these relations when transporting marks.

`ValidateParameters(id, q, exponents)` takes unreduced integer
exponents in `Inputs` order. It checks the field branch, full
reciprocal periods and disjointness. Trivial or isolated quadratic
degree-one coordinates use the fixed-symbol series. Counting and
mark validation use arbitrary-precision field sizes without a
cyclotomic conductor limit.

`Character(id)` replays a row in the same rank and residue branch.
Changing the branch changes its ID, even when the polynomial degree
agrees. Native comma-separated GSp labels coexist with the established
Sp labels and IDs. `ClassCatalog(squareClass, multiplier)` opens the
existing class catalog in the same dimension. Its supplied classes
can be passed directly to the value evaluator below.

Run the [package-only character example](examples/GSpCharacters/Program.cs)
after building the package. Exact fixtures cover complete catalogs
through rank three and selected rank-four families in both odd
residue branches, with field sizes 3, 5, 7, 9, 25 and 27.

### GSp ordinary values on marked classes

Call `catalog.Expression(characterId, label)` with a class from
`ClassCatalog`. The complete formula retains square/nonsquare
multiplier branches, the coupled determinant generators and fixed
scalar powers. Nonuniform residual Sp rows use the existing local
Green/Fourier calculation. A nonuniform negative dual symbol uses the
simultaneous pair of ordered Sp constituents on square multipliers;
its odd Gauss-root terms cancel. A multiplier self-twist of order two
forces zero on the nonsquare coset.

`Terms` preserves the native ordered polynomial coefficients,
free determinant arguments followed by omega, and fixed `Powers`.
The immutable `CharacterArgument` nodes distinguish constants,
supplied eigenvalues, integer powers, Frobenius, norms and products.
A norm of a product stays a norm node. A unitary determinant retains
its alternating Frobenius product and multiplier powers.

```csharp
using Chevie;

var catalog = OrdinaryCharacterSelector.GSp(2, qMod4: 1);
var fork = catalog.Characters(limit: 100).Items.Single(row =>
    row.NegativeSymbol?.Rank == 2 && row.NegativeIsDegenerate);
var classes = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare);
var label = classes.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Exchanged, 1, "11"));
var expression = catalog.Expression(fork.Id, label);
var point = new Dictionary<string, Rational> {
    ["mu"] = new(1, 8), ["rho"] = new(1, 16)
};
Console.WriteLine(expression.Degree.Evaluate(9));
Console.WriteLine(expression.Specialize(9, point, [0]).Value);
Console.WriteLine(expression.Specialize(9, point, [4]).Value);
// 738
// -82
// 82
```

`Variables` lists the exact case-sensitive class names, in multiplier,
free-primary and occupied-root order. Values are rational turns modulo
one. Specialization checks the odd prime power, chosen residue,
multiplier square class, root equation, full signed class periods,
disjointness and free dual orbit conditions. These checks also apply
to a zero expression. Changing the chosen root transports the entire
rational-label tuple; the two roots are not independent inputs.

Character digits are unreduced integers in `Character.Inputs` order,
with omega last. For a unitary factor of multiplicity m,
theta^(q^d+1) = omega^m: compensating the omega digit preserves the
value. `ValidateParameters(q, point, digits)` checks the marked domain
without constructing cyclotomic roots. Exact specialization accepts
arbitrary-precision extension sizes with characteristic at most
2⁵³ − 1. Each reduced phase conductor must fit Int32 for the existing
cyclotomic representation.

The algorithms accept arbitrary rank and supplied Jordan profiles.
`maximumTerms` bounds the complete expansion and collected terms;
exceeding it reports an error. Exact fixtures cover selected classes
through rank six, both multiplier branches, fields 3, 7, 9, 25 and 27,
and both constant multipliers. These are finite parity checks.
The package-only [value example](examples/GSpValues/Program.cs)
reproduces the output above. The same engine also supplies the common
selector API below.

### GSp selector replay and term pages

The same `OrdinaryCharacterSelector.GSp` catalog exposes `Classes`,
`Class(id)`, `Expression(characterId, classId)` and `ExpressionPage`.
Character IDs are unchanged. Class IDs retain the rank, odd residue,
side, native index and complete rational profile label. Square-multiplier
families precede nonsquare families, including profiles whose
multiplicity is zero at a small field.

Each `GSpClassFamily` carries its canonical `Class`, full joint
`Representatives`, trace pairs, capacities, centralizer and class size.
Its `Multiplicity` counts all (q−1)/2 multipliers in the branch.
This differs from `GSpJordanClass.ClassMultiplicity`, which counts
one fixed multiplier. `Multiplicity(id, q)` accepts either side's ID;
`ClassCount(q)` sums both branches and agrees with `CharacterCount(q)`.
Counting uses arbitrary-precision field sizes.

`Class.Inputs` follows the native selector order: mu, occupied rho,
then free class marks. The supplied-class expression's `Variables`
keeps its established order. Both routes accept the same exact names
in a dictionary and preserve the supplied rational turns.

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.GSp(2, qMod4: 1);
var row = selector.Characters(limit: 100).Items.Single(r =>
    r.NegativeSymbol?.Rank == 2 && r.NegativeIsDegenerate);
var column = selector.Classes(limit: 100).Items.Single(c =>
    c.Class.SelfDual is [{ Root: GSpRoot.Exchanged, UnipotentLabel: "11" }] && c.Orbits.Count == 0);
var page = selector.ExpressionPage(row.Id, column.Id, limit: 1);
Console.WriteLine($"{page.Terms.Items.Count} term; next {page.Terms.NextOffset}");

var point = selector.Representative(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["rho"] = new(1, 16) }, [0]);
var reopened = OrdinaryCharacterSelector.GSp(2, qMod4: 1);
var value = reopened.Specialize(point);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Value);
Console.WriteLine(reopened.Specialize(row.Id, column.Id, 9, point.Eigenvalues, [4]).Value);
// 1 term; next 1
// 738
// -82
// 82
```

Family pages construct one prefix and one lookahead entry. A term page
retains both family IDs, the field residue and all formal phase trees.
Continue with `Terms.NextOffset` until null; earlier offsets replay
the same order. The last selected pair is reused when its IDs and
`maximumTerms` agree. The budget applies to the complete expansion,
including terms outside the requested page.

`Representative` validates and copies class turns and unreduced dual
digits without expanding a character sum. It retains omega, the chosen
root and the coupled rational-label tuple. `Specialize(point)` replays
the IDs in a compatible reopened catalog and evaluates every term.
Zero values still check all field, branch, name and orbit conditions.

The [package-only selector example](examples/GSpSelection/Program.cs)
reproduces the output above. Exact metadata fixtures are complete
through rank three on both odd residues; selected values include mixed
and nonuniform cases through rank five. The adjoint PGSp selector below
retains scalar-action strata and center descent. The
[finite-image PSp selector](#finite-image-psp-ordinary-values) retains
individual Sp marks under scalar negation. The existing `GreenTable.PSp` and `UnipotentValues.PSp` continue to use
the [adjoint PGSp convention](#adjoint-psp-in-odd-characteristic).

### Adjoint PGSp ordinary values

`OrdinaryCharacterSelector.PGSp(n, qMod4)` opens the full rational adjoint
group PGSp(2n,q), of order |Sp(2n,q)|. For odd q the finite image
PSp = Sp/{±I} has index two in PGSp. This ordinary selector and the
existing [adjoint table convention](#adjoint-psp-in-odd-characteristic)
both concern PGSp.

`Classes` and `Class(id)` retain the square/nonsquare multiplier branch,
a canonical rooted profile and `ScalarOrder` one or two. Root exchange
is normalized through one common GSp similitude orbit. A scalar must
preserve complete primary partitions and the entire rational-label tuple.
`SelfDualFixed` records this rooted-tuple condition. Multiplicities count
fixed trace primaries singly and nonfixed primaries in complete negation
pairs of the same partition. `CentralizerOrder` includes the scalar
component exactly once; `ClassSize` is the size of one PGSp class.

`Characters` records the positive/negative symbols, full free reciprocal
orbits, their `QuadraticSigns` and the `MultiplierSolution`. A quadratic
sign +1 requires an even determinant start, and −1 an odd start.
`MultiplierConstant` and `ScalarWeights` keep the dependent exponent

```text
omega = (MultiplierConstant(q) − ScalarWeights · k) / 2.
```

The catalog retains the branches for which this is integral and trivial
on the full GSp scalar center. A multiplier self-twist of order two
identifies the two solutions; otherwise solutions zero and one remain
separate native labels. Free moduli and the multiplier form a coupled
group. Reducing a unitary start modulo q^d+1 can transport the solution
label. Supply unreduced starts and preserve that transport.

`Expression` and `ExpressionPage` reuse the GSp engine. Each term keeps
the free formal `Arguments`, fixed `Powers` and an explicit dependent
`Multiplier` with argument, constant, weights and solution. Nonuniform
terms and native order are preserved. `Representative` validates the
marked class scalar stratum and both orbit domains, copies the inputs,
and exposes the resulting `MultiplierExponent`. `Specialize` evaluates
the full sum exactly, independently of previously requested term windows.

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.PGSp(1, qMod4: 1);
Console.WriteLine(selector.GroupOrder.Evaluate(9));
Console.WriteLine(selector.ClassCount(9));
var row = selector.Characters(limit: 100).Items.Single(r =>
    r.Orbits is [{ Degree: 1, Sign: -1 }] && r.MultiplierSolution == 0);
var column = selector.Classes(limit: 100).Items.Single(c =>
    c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
    c.ScalarOrder == 1 && c.Orbits is [{ Degree: 1, Sign: -1 }]);
var point = selector.Representative(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 80) }, [2]);
Console.WriteLine(point.MultiplierExponent);
var value = OrdinaryCharacterSelector.PGSp(1, qMod4: 1).Specialize(point);
var z = Cyclotomic.RootOfUnity(10);
Console.WriteLine(value.Value.Equals(-(z + z.Conjugate())));
// 720
// 11
// -1
// True
```

This is PGSp(2,9) = PGL(2,9). The [package-only example](examples/PGSpSelection/Program.cs)
runs the same code. Scaling a marked lift by a base-field scalar z
transports mu by z² and rho and every free eigenvalue by z. Correctly
transported lifts give equal values; rational marks and scalar strata
are validated even for zero expressions.

The algorithms accept arbitrary rank, with `maximumTerms` bounding
complete expansions. Counts use arbitrary-precision field sizes.
Marked values use characteristic at most 2⁵³−1 and reduced cyclotomic
conductors fitting Int32. Exact fixtures cover complete native catalogs
through rank three and a nonzero nonuniform correction in rank four,
including fields 9, 25 and 27. Canonical profiles and immutable supplied
lifts do not construct finite-field coordinates or matrix representatives.

### Finite-image PSp ordinary values

`OrdinaryCharacterSelector.PSp(n, qMod4)` opens the finite image
PSp(2n,q) = Sp(2n,q)/{±I} for odd q, of order |Sp|/2.
This is the index-two subgroup of the rational adjoint PGSp(2n,q).
The existing `GreenTable.PSp` and `UnipotentValues.PSp` factories
continue to use their documented adjoint PGSp convention.

`Classes` retains each individual rational Sp label and chooses a
canonical decorated lift modulo scalar negation. Root exchange acts
on the entire fixed-space tuple. `ScalarOrder` is two precisely when
negation preserves the complete primary partitions and those individual
labels. Its centralizer is ScalarOrder·|C_Sp(lift)|/2; its class size
is the Sp lift class size divided by ScalarOrder. A nonsquare
similitude does not fuse the PSp rational labels.

`Characters` keeps the ordered negative beta sets and the exact
parity of every free determinant start. The scalar offset plus the
partition-size-weighted sum of these starts is even. No multiplier
character is supplied. Both ordered constituents survive when their
central sign is trivial. The degree is that of one individual Sp
irreducible, including the negative-factor component index.

`Expression` reuses the individual Sp evaluator, including both
nonuniform dual factors. Its `Terms` have coefficient
RationalPart + G·GaussCoefficient, where G is √q for q ≡ 1 and i√q
for q ≡ 3 modulo four. Fixed quadratic powers and native term order
are retained. `ExpressionPage` windows the complete expression;
`maximumTerms` bounds its full expansion. `Specialize` returns
an exact `CyclotomicRadicalValue` and checks the decorated scalar
stratum even when all terms vanish.

This example uses PSp(2,9) = PSL(2,9), isomorphic to A6.
The Steinberg value on a regular nonsplit torus is −1.

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.PSp(1, qMod4: 1);
Console.WriteLine(selector.GroupOrder.Evaluate(9));
Console.WriteLine(selector.ClassCount(9));
var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits.Count == 0 &&
    r.NegativeSymbol == null && r.Degree.Evaluate(9) == 9);
var column = selector.Classes(limit: 100).Items.Single(c =>
    c.Orbits is [{ Degree: 1, Sign: -1 }] && c.ScalarOrder == 1);
var point = selector.Representative(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["x1"] = new(1, 10) }, []);
var value = OrdinaryCharacterSelector.PSp(1, qMod4: 1).Specialize(point);
Console.WriteLine(value.Value.Constant);
var negated = selector.Specialize(row.Id, column.Id, 9,
    new Dictionary<string, Rational> { ["x1"] = new(3, 5) }, []);
Console.WriteLine(value.Value.Equals(negated.Value));
// 360
// 7
// -1
// True
```

After packing into `artifacts`, run the
[package-only example](examples/PSpSelection/Program.cs) from the repository root:

```sh
dotnet run --project examples/PSpSelection -c Release \
  -p:RestoreAdditionalProjectSources="$PWD/artifacts"
```

The example uses only the installed package. An immutable `Representative` copies
the marked inputs and replays in an identically scoped selector.
For rooted tuples fixed by exchange, scalar negation transports every
free class turn by 1/2 within that chart. Other tuples are first
normalized to their canonical rooted lift.

The algorithms accept arbitrary positive rank and arbitrary-precision
odd field sizes for counts. Marked specialization accepts characteristic
at most 2⁵³−1, independently of extension size; reduced cyclotomic
conductors must fit Int32. Exact source fixtures cover complete
catalogs through rank three on both residues, selected rank-four
mixed nonuniform values, term pages and nonprime fields. Independent
rank-one regressions use A4, A5, PSL(2,7) and A6. These checks do not
enumerate full higher-rank character tables.

### Characteristic-two Sp catalog foundations

`OrdinaryCharacterSelector.SpCharacteristicTwo(n)` opens native ordinary
character and class metadata for Sp(2n,q) with q a power of two.
The equivalent class-side constructor
`new SpCharacteristicTwoClassCatalog(2 * n)` uses the vector dimension.
This API provides exact counts, degrees, centralizers and replayable
IDs. [Ordinary expressions, term pages and exact marked values](#characteristic-two-sp-ordinary-values)
use these same native inputs.

`SpCharacteristicTwoJordanClass` accepts immutable `SpPrimary`
decorations and at most one `SpCharacteristicTwoBlock`. Its unique
self-dual eigenvalue is one; no plus/minus split or root orientation
is supplied. The block keeps its exact rational label, Jordan
partition, `EpsilonZeroParts`, geometric support and component index.
For example, `22` and `(22)` have different epsilon data, whereas
`4(11)` and `4(2)` distinguish two rational components of one
geometric regular class. Similitude fusion is trivial here.

The shared reciprocal counter uses the characteristic-two
Artin–Schreier trace pools, excluding y=0. In degree one their counts
are (q−2)/2 for split pairs and q/2 for nonsplit pairs. `OrbitCount`
retains exact higher-degree Möbius inversion. Repeated primary
partitions select distinct orbits without replacing epsilon or
rational marks. `ClassMultiplicity`, `CentralizerOrder` and `ClassSize`
are exact rational polynomials.

`Characters` retains one positive dual symbol and free GL/GU
partitions. Its torus moduli q^d−sign are odd. Full signed returns
and disjointness are checked by `ValidateParameters` or
`ValidateOrbits`; no odd-field parity or isolated quadratic
parameter is imposed. `Multiplicity` returns zero for unavailable
small-field shapes while preserving their positions in the stream.

```csharp
using Chevie;
using System.Numerics;

var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(2);
Console.WriteLine(selector.GroupOrder.Evaluate(2));
Console.WriteLine(selector.ClassCount(2));
var epsilonZero = selector.ClassCatalog.ClassInfo([], new(2, "(22)"));
Console.WriteLine(string.Join(",", epsilonZero.SelfDual!.EpsilonZeroParts));
var first = selector.ClassCatalog.ClassInfo([], new(2, "4(11)"));
var second = selector.ClassCatalog.ClassInfo([], new(2, "4(2)"));
Console.WriteLine(first.CentralizerOrder.Evaluate(4));
Console.WriteLine(first.TypeName != second.TypeName && first.ClassSize == second.ClassSize);
var q = BigInteger.Pow(2, 100);
Console.WriteLine(selector.CharacterCount(q) == q * q + 2 * q + 3);
// 720
// 11
// 2
// 32
// True
// True
```

The [package-only example](examples/SpCharacteristicTwoCatalog/Program.cs)
runs after packing into `artifacts`:

```sh
dotnet run --project examples/SpCharacteristicTwoCatalog -c Release \
  -p:RestoreAdditionalProjectSources="$PWD/artifacts"
```

The catalog is arbitrary-rank and field sizes use `BigInteger`.
Prefix pages construct no ordinary value expansion or full Green
table. Exact source fixtures cover complete catalogs through rank four
and selected mixed/repeated classes through rank six. Independent
checks include SL(2,2) ≅ S3, SL(2,4) ≅ A5, SL(2,8), Sp(4,2) ≅ S6,
symbolic degree/class mass identities and counts at q = 2¹⁰⁰.
These bounds describe the tests, separately from the algorithm's domain.

### Characteristic-two Sp ordinary values

The same `OrdinaryCharacterSelector.SpCharacteristicTwo(n)` catalog
localizes every ordinary row on its characteristic-two Jordan classes.
`Expression(characterId, classId)` retains the selected native
identities; `Expression(characterId, jordanClass)` accepts an arbitrary
supplied `SpCharacteristicTwoJordanClass` in the same dimension.
Both use the shared Sp torus expansion and exact Green providers.
The single fixed space carries the entire cuspidal rank h(h+1);
its relative Green column has normalization q^(h(h+1)/2).
Epsilon marks and rational component labels stay attached to that column.

`Terms` gives rational polynomial coefficients and formal determinant
arguments, including Frobenius and proper norms. Nonprincipal
Springer terms remain in the sum. `ExpressionPage` windows the native
complete-expression order; `maximumTerms` bounds the full expansion.
`Specialize` checks both class and dual signed-return, full-period,
disjointness and exact-name conditions, including for zero expressions.
Its result contains an integral degree, exact cyclotomic value and
every term contribution. `Representative` copies valid marks for
replay in an identically scoped selector.

This Sp(6,4) example has a nonuniform Sp(4) residual row. Exchanging
the regular rational labels changes the nonuniform contribution while
retaining the common constant term. The complete value at the first
label is 1 − 2(ζ5 + ζ5⁻¹).

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(3);
var row = selector.Characters(limit: 1000).Items.Single(r =>
    r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) && r.PositiveSymbol.Lower.Count == 0 &&
    r.Orbits is [{ Degree: 1, Sign: -1 }]);
var columns = selector.Classes(limit: 1000).Items.Where(c =>
    c.Orbits is [{ Degree: 1, Sign: -1 }] && c.Class.SelfDual?.Rank == 2).ToArray();
var first = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(11)");
var second = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(2)");
var expression = selector.Expression(row.Id, first.Id);
Console.WriteLine(expression.Terms.Count);
var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 5) };
var point = selector.Representative(row.Id, first.Id, 4, turns, [1]);
var value = OrdinaryCharacterSelector.SpCharacteristicTwo(3).Specialize(point);
Console.WriteLine(value.Degree);
var z = Cyclotomic.RootOfUnity(5);
Console.WriteLine(value.Value == 1 - 2 * (z + z.Conjugate()));
var other = selector.Specialize(row.Id, second.Id, 4, turns, [1]);
Console.WriteLine(value.Value + other.Value == 2);
// 3
// 14742
// True
// True
```

The [package-only value example](examples/SpCharacteristicTwoValues/Program.cs)
runs after packing:

```sh
dotnet run --project examples/SpCharacteristicTwoValues -c Release \
  -p:RestoreAdditionalProjectSources="$PWD/artifacts"
```

The algorithm accepts arbitrary rank and arbitrary-precision powers of
two; only reduced cyclotomic conductors must fit Int32. Tests separate
field size from conductor size, including a proper norm and nonuniform
correction at q = 2¹⁰² with reduced phase order three. Exact source
fixtures cover all symbolic family pairs in ranks one and two,
selected mixed cases in ranks three and four, and a higher nonprincipal
series in rank six. Independent checks use S3 and A5 values,
the full Sp(4,2) ≅ S6 character orthogonality identities, and the
existing characteristic-two unipotent provider.
[Characteristic-two GSp](#characteristic-two-gsp-multipliers-and-values) uses the same Sp engine with explicit multiplier normalization.

### Characteristic-two GSp multipliers and values

For q a power of two, the map g ↦ (g/√μ, μ) identifies GSp(2n,q)
with Sp(2n,q) × F_q^×. The square root is unique. In rational turns
it is μ·q/2 modulo one, since squaring is invertible on the odd-order
base-field multiplicative group.

`OrdinaryCharacterSelector.GSpCharacteristicTwo(n)` provides native
character/class pages, replayable IDs, exact counts, selected expressions,
ordered term pages and exact marked values. The free determinants see
g/√μ; the final input `omega` is an independent character of μ,
with modulus q−1. Scalar multiplication by z acts through omega(z²).
Every Sp epsilon/rational mark remains distinct, and all multiplier
twist stabilizers equal one.

`new GSpCharacteristicTwoClassCatalog(2 * n)` counts profiles at one
fixed multiplier. Its `ClassInfo(primary, selfDual)` accepts the
existing `SpPrimary` and `SpCharacteristicTwoBlock` decorations.
The ordinary selector counts all q−1 multipliers; its class and character
multiplicities both acquire that factor. Class sizes stay equal to their
Sp counterparts; full GSp centralizers acquire q−1.

A supplied catalog may use `new GSpMultiplier("a")` or
`GSpMultiplier.One`. Primary names reserve the multiplier name.
`NormalizeEigenvalues(q, marks)` validates the original turns and returns
the exact Sp turns in `IsometryClass.Primary` order. No independent
square-root mark is supplied. The formal primitive constant −1 has
odd-characteristic domain and is rejected here.

The mixed nonuniform example below has value
omega(μ)·[1 − 2(ζ5 + ζ5⁻¹)] at q=4. Exchanging the two regular rational
labels reverses the correction, retaining the common omega(μ) term.

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(3);
var row = selector.Characters(limit: 1000).Items.Single(r =>
    r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) && r.PositiveSymbol.Lower.Count == 0 &&
    r.Orbits is [{ Degree: 1, Sign: -1 }]);
var columns = selector.Classes(limit: 1000).Items.Where(c =>
    c.Class.SelfDual?.Rank == 2 && c.Orbits is [{ Degree: 1, Sign: -1 }]).ToArray();
var first = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(11)");
var second = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(2)");
var marks = new Dictionary<string, Rational> {
    ["mu"] = new(1, 3), ["x1"] = new Rational(1, 5) + new Rational(2, 3)
};
var point = selector.Representative(row.Id, first.Id, 4, marks, [1, 1]);
var value = OrdinaryCharacterSelector.GSpCharacteristicTwo(3).Specialize(point);
var z = Cyclotomic.RootOfUnity(5);
var omega = Cyclotomic.RootOfUnity(3);
Console.WriteLine(value.Value == omega * (1 - 2 * (z + z.Conjugate())));
Console.WriteLine(value.Value + selector.Specialize(row.Id, second.Id, 4, marks, [1, 1]).Value == 2 * omega);
// True
// True
```

The [package-only example](examples/GSpCharacteristicTwoValues/Program.cs)
also reports the exact degree and term count. Both
`Expression(characterId, classId)` and
`Expression(characterId, suppliedJordanClass)` use the shared Sp
Fourier/Green kernel before collecting formal determinant arguments.
The public `CharacterArgument.EvenSquareRoot` node preserves the
source's exact multiplier chart, including inside Frobenius and norm
expressions. Terms are compared structurally before specialization.

The domain is arbitrary rank and arbitrary-precision powers of two.
The complete expansion budget is explicit; reduced cyclotomic conductors
must fit Int32. Exact source fixtures cover catalogs through rank four,
all symbolic pairs in ranks one and two, and selected mixed/nonuniform
and norm cases in ranks three and four. Independent checks include
GSp(2,q)=GL(2,q), exact class and degree mass identities, nonprime fields,
scalar transport and a power-of-two field of size 2¹⁰⁰.
[Characteristic-two PSp and PGSp](#characteristic-two-symplectic-quotients) have distinct native lift charts and replay IDs.

### Characteristic-two symplectic quotients

`OrdinaryCharacterSelector.PSpCharacteristicTwo(n)` opens the finite
image of Sp, and `PGSpCharacteristicTwo(n)` opens the full rational
adjoint group. In characteristic two both rational groups identify with
Sp(2n,q): the rational scalar kernel of Sp is trivial, and squaring is
invertible on F_q^×. Their native IDs and lift inputs retain the selected
quotient convention.

Both factories return a `ProjectiveSymplecticCharacteristicTwoSelector`.
Its `Quotient` is `SymplecticQuotientKind.FiniteImage` or
`Adjoint`. Character families retain every ordered Sp symbol and
free determinant input. The adjoint pullback is the unique
center-trivial GSp extension: 2b=0 modulo q−1 forces omega exponent b=0.
No omega coordinate is accepted by either quotient evaluator.

PSp class inputs are the normalized Sp eigenvalue turns. PGSp class
inputs retain the original GSp multiplier mu and free eigenvalues;
normalization divides them by the unique √mu. The class catalog
supports arbitrary supplied Jordan decorations, including mixed classes,
nonprincipal terms and epsilon/rational marks. `ClassInfo` takes the
existing `SpPrimary` and `SpCharacteristicTwoBlock` inputs.
`Class.Lift` exposes the chosen covering chart, and
`Class.IsometryClass` retains the canonical Sp decorations.
Class multiplicities, centralizers, sizes and group order equal their
Sp counterparts; the rational scalar order is one.

Selected and supplied-profile `Expression`, `ExpressionPage`,
`Representative` and `Specialize` use the shared Sp/GSp engine.
Native terms are compared structurally, with coefficient-by-coefficient
fixtures before specialization. Immutable points replay only in the
same quotient, rank and original lift chart. Domain checks also apply
when the symbolic expression is zero.

An independent Sp(4,8) check uses the rank-three action on 585 lines.
The long-root parabolic selects the symbols (0,2 | 1) and (1,2 | 0),
of degrees 324 and 260. The line graph has adjacency eigenvalues
72, 7 and −9. Counting fixed lines F and moved-adjacent images A gives
the first constituent (A+9F−81)/16 and the second F−1 minus the first.
Over F8=F2[alpha]/(alpha³+alpha+1), this gives:

| Supplied element in paired basis | Fixed / adjacent images | Ordered values |
| --- | --- | --- |
| f1 ↦ f1+e1 | 73 / 0 | 36, 36 |
| diag(alpha,alpha²,alpha⁻¹,alpha⁻²) | 4 / 77 | 2, 1 |

The following adjoint lift has mu=alpha⁶ and unique root alpha³.
Its original alpha⁴,alpha⁵ eigenvalues normalize to alpha,alpha².

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.PGSpCharacteristicTwo(2);
var row = selector.Characters(limit: 1000).Items.Single(r => r.Orbits.Count == 0 &&
    r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 2 }) &&
    r.PositiveSymbol.Lower.SequenceEqual(new[] { 1 }));
var split = selector.Classes(limit: 1000).Items.Single(c => c.Class.SelfDual == null &&
    c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] &&
    c.Orbits.All(o => o.Partition.SequenceEqual(new[] { 1 })));
var marks = new Dictionary<string, Rational> {
    ["mu"] = new(6, 7), ["x1"] = new(4, 7), ["x2"] = new(5, 7)
};
var point = selector.Representative(row.Id, split.Id, 8, marks, []);
Console.WriteLine(OrdinaryCharacterSelector.PGSpCharacteristicTwo(2).Specialize(point).Value);
// 2
```

The [package-only example](examples/ProjectiveSymplecticCharacteristicTwo/Program.cs)
runs both quotient charts. The independent tests also distinguish the
nonprojective scalar twist: if theta(alpha)=ζ7, the GSp multiplier
exponent four gives theta(alpha³)=ζ7³ at mu=alpha⁶. Squaring the
scalar-transvection lift gives degrees 324 and 260 times ζ7⁶.

The implementation accepts arbitrary rank and arbitrary-precision powers
of two, with an explicit complete-expansion budget and Int32 reduced
cyclotomic conductors. Exact quotient fixtures cover catalogs through
rank four, every symbolic pair in ranks one and two, and selected mixed
and nonuniform cases in ranks three and four. Independent geometric
counts are bounded to this F8 rank-two case.

### Odd SO character values

The odd SO selector evaluates ordinary irreducibles on every supplied
Jordan profile represented by its class catalog. The dual fixed spaces
carry symplectic unipotent rows, including nonuniform rows. The expression
retains the determinant arguments, fixed quadratic powers and rational
class labels.

This SO(7) example induces a cuspidal SO(5) row through a line Levi.
Exchanging `2,2(11)` with `2,2(2)` changes the two formal coefficients
from (q − 1)/2 to −(q + 1)/2.

```csharp
using Chevie;

var so = OrdinaryCharacterSelector.SOOdd(3);
var row = so.Characters(limit: 200).Items.Single(r => r.Label == "(0,1,2 | ) +1[1]");
var column = so.Classes(limit: 200).Items.Single(c => c.Label == "+ 1 − split 2,2(11) +1[1]");
var expression = so.Expression(row.Id, column.Id);
var point = so.Specialize(row.Id, column.Id, 7,
    new Dictionary<string, Rational> { ["x1"] = new(1, 6) }, [1]);
Console.WriteLine($"terms {expression.Terms.Count}, value {point.Value}");
// terms 2, value 3
```

`SOOddSelection` adds `Expression` and `Specialize` to the existing
reciprocal selector type. IDs keep their group, rank and side checks.
The optional `maximumTerms` bounds the native expansion. A pair and
budget reuse the last immutable expression.

For directly supplied data, construct `SOOddJordanClass` with signed
`SpPrimary` factors and `SOOddSelfDualBlock` labels at +1 and −1.
The positive block is compulsory and can be a line. A negative block
requires its Witt sign. Then construct `SOOddCharacterExpression`
with named `SpCharacterFactor` entries and optional positive and
negative `SpResidualCharacter` rows. These types describe the
symplectic factors of the dual group. `spinorTwist` applies an
additional spinor-norm character.

`Terms` preserves the source encounter order. `QuadraticMinusOne`
denotes (−1)^((q − 1)/2). When this sign occurs, `Branches` exposes
both residues 1 and 3 modulo four with adjusted coefficients.
`QuadraticPowers` records the other fixed phases. Specialization
checks both lists of full reciprocal orbits before evaluating exact
cyclotomic values, including when the symbolic sum is empty.

The field size is an arbitrary-precision odd prime power. Its
characteristic must be at most 2⁵³ − 1. Reduced cyclotomic
conductors must fit `Int32`, and dense exact arithmetic
can be costly at smaller conductors. Family counts continue to
accept arbitrary-precision prime powers.

### Orthogonal isometries and similitudes

For odd q, choose the conjugating group first. The factories on
`OrdinaryCharacterSelector` take Lie rank n. Standalone class catalogs
take the vector dimension.

| Group or class scope | Entry point | What the catalog counts |
| --- | --- | --- |
| [Odd O and finite images](#odd-dimensional-o-and-its-finite-images) | `OOdd(n)`, `POImageOdd(n)`, `PSOImageOdd(n)` | Both central and determinant signs in O, one normalized SO representative in either image |
| [Odd GO and GSO](#odd-dimensional-go-and-gso) | `GOOdd(n)`, `GSOOdd(n)`, `GOOddClassCatalog(2*n+1)` | All q−1 scalars, with separate GO and GSO IDs |
| [Even GSO](#even-dimensional-gso-ordinary-values) | `GSOEven(n)`, `GSOCharacterCatalog(2*n)` | All multipliers, retaining proper orientations |
| [Even O](#even-dimensional-o-ordinary-values) | `OEven(n)`, `OEvenClassCatalog(2*n)` | Signed [character extensions and inductions](#even-dimensional-o-character-catalogs) on [both class components](#even-dimensional-o-class-catalogs) with rational discriminants |
| [Proper classes](#even-dimensional-gso-fixed-multiplier-classes) | `GSOClassCatalog(2*n)` | One fixed multiplier under GSO conjugacy |
| [Even GO](#even-dimensional-go-ordinary-values) | `GOEven(n)`, `GOCharacterCatalog(2*n)` | All multipliers and both determinant components, with [ordered restrictions and extensions](#even-dimensional-go-character-catalogs) |
| [Full classes](#even-dimensional-go-fixed-multiplier-classes) | `GOClassCatalog(2*n)` | One fixed multiplier under GO conjugacy |
| [Rational adjoint PSO](#even-dimensional-pso-ordinary-values) | `PSOEven(n)`, `PSOClassCatalog(2*n)` | GSO modulo rational scalars, including any orientation exchange |
| [Finite image of even SO](#finite-image-of-even-so) | `PSOImageEven(n)` | SO modulo ±I, retaining individual SO constituents and rational classes up to negation |
| [Finite image of even O](#finite-image-of-even-o) | `POImageEven(n)` | O modulo ±I, with both determinant components, discriminant marks and Clifford choices |
| [Full rational PGO](#even-dimensional-pgo-ordinary-values) | `PGOEven(n)`, `PGOClassCatalog(2*n)` | GO modulo rational scalars, with both multiplier square classes |

For even GO and GSO, `ClassCount(q)` on a fixed-multiplier catalog counts
one multiplier. The default branch is square. Set `multiplierSquareClass`
and `qMod4` for the desired field. `MultiplierBranchClassCount(q)`
sums over all (q−1)/2 multipliers in that square class.

Class filters change page offsets. Family IDs keep their positions in
the complete catalog. Use `Class(id)` to replay a family within the
selected scope. A square-multiplier filter on `PSOEven` still uses
adjoint conjugacy. Choose `PSOImageEven` for conjugacy by SO itself.

### Replaying an isometry and comparing lifts

Use `Representative` to copy the named eigenvalue turns and the
ordered, unreduced character starts. Direct `Specialize` calls and
replay pair the same input snapshot with every term, even when the
trace vanishes. A family ID belongs to one group, dimension, Witt
form and field branch. Reopen that selector to replay it.

For a finite projective image, `SpecializeLift` takes a validated
point from the covering selector. The effect of negating a lift depends
on the parity of the dimension.

| Image selector | Lift selector | Effect of g ↦ −g |
| --- | --- | --- |
| `POImageOdd`, `PSOImageOdd` | `OOdd` | Reverse `ScalarSign` and keep h = det(g) g. The character needs `CentralSign == 1`. |
| `POImageEven` | `OEven` | Exchange the fixed spaces with their discriminants and translate free roots by half a turn. The determinant component stays fixed. |
| `PSOImageEven` | `SOEven` | Exchange the fixed spaces and translate the roots. Transport the proper orientation as well. |

In even dimension the two determinant extensions agree on −I.
Their traces on the reversing component have opposite signs.
`FullScalarOrder` measures symmetry of the marked spectrum under
negation. The class size uses `ScalarOrder`, which can be smaller
when negation exchanges proper SO frames. For conjugacy by rational
similitudes use [PSO](#even-dimensional-pso-ordinary-values) or
[PGO](#even-dimensional-pgo-ordinary-values).

### Odd-dimensional O and its finite images

For odd q and n ≥ 1, every g in O(2n+1,q) has a unique decomposition
g = c h with c = det(g) in {+1, −1} and h in SO. Open
`OrdinaryCharacterSelector.OOdd(n, qMod4)` with residue 1 or 3.
Each SO row occurs twice, ordered by `CentralSign` +1 then −1.
This is the action of −I on the representation. Each SO class occurs
in both determinant components, ordered by `ScalarSign` +1 then −1.
The class size and row degree agree with SO. Each O centralizer has
twice the order of its SO factor.

All free marks describe h and its SO character. On a row with
`CentralSign == -1`, each term ends with the fixed power c¹ in
`Powers`. This keeps the scalar separate from the polynomial
coefficient and the free character exponents. For example, evaluate
the determinant character on I and −I in O(3,3).

```csharp
using Chevie;

var group = OrdinaryCharacterSelector.OOdd(1, qMod4: 3);
var determinant = group.Characters().Items.Single(r =>
    r.CentralSign == -1 && r.NegativeSymbol is null && r.Degree == LaurentPolynomial.One);
var lifts = group.Classes().Items.Where(c => c.Orthogonal.Label == "+ 11").ToArray();
var roots = new Dictionary<string, Rational>();
foreach (var c in lifts)
    Console.WriteLine(group.Specialize(determinant.Id, c.Id, 3, roots, []).Value);
```

The output is `1` followed by `-1`. Use `POImageOdd(n, qMod4)`
for O/{±I} and `PSOImageOdd(n, qMod4)` for the projective image of
SO. Both identify a projective class by its unique determinant-one
lift h. SO has trivial scalar kernel here. Each selector keeps its
own IDs, with both sign properties null. The `Orthogonal` properties
give the common SO families.

`SpecializeLift` on either image accepts an O representative with
central sign +1. It checks this condition even at a zero of the
character. The [package example](examples/OOddSelection/Program.cs)
evaluates both lifts, then replays a projective point and reads a
term page. [Odd SO field and conductor limits](#odd-so-character-values)
apply to marked values.

### Odd-dimensional GO and GSO

`OrdinaryCharacterSelector.GOOdd(n, qMod4)` and
`GSOOdd(n, qMod4)` select the general and special orthogonal
similitude names in odd vector dimension 2n+1. Both use the same
rational group SO(2n+1,q) × F_q^× at odd q; their native IDs retain the
requested name and residue branch.

The chart is g=c h, with h in SO and c the actual scalar. If g has
multiplier mu, then c=det(g)/mu^n and c²=mu. The class input describes
h through an existing `SOOddJordanClass` and supplies c separately.
The free eigenvalue turns x1,x2,… belong to h. They are followed by c
in `Class.Inputs`. The row inputs are the ordered SO determinants
k1,k2,… followed by `scalar` of modulus q−1. Its value is
chi(h)·eta(c).

`GOOddClassCatalog(2 * n + 1, qMod4)` enumerates the native
profiles and checks supplied SO inputs through `ClassInfo`.
`new GOOddJordanClass(soClass)` also constructs a supplied profile
for `Expression(characterId, profile)`. The class retains h as
`OrthogonalClass`, including the two fixed spaces, Witt and
discriminant signs, and all rational unipotent labels. Both catalogs
include every scalar value: class/character multiplicities and full
centralizers acquire q−1. Degrees and individual class sizes stay equal
to those of SO.

Selected expressions and `ExpressionPage` preserve the native term
order, fix the chosen q modulo four and append the scalar argument.
Every nonuniform SO contribution remains in the sum.
`Representative` copies exact marked inputs for replay;
`Specialize` validates the scalar's base-field period and both
full/disjoint SO orbit domains, including for zero expressions.
Names are case-sensitive, and GO, GSO and residue IDs are distinct.

At q=3, SO(3,3)=PGL(2,3)=S4. An odd scalar character at c=−1
negates the SO value even though the multiplier c² is one:

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.GSOOdd(1, 3);
var row = selector.Characters(limit: 100).Items.Single(r =>
    r.Orbits.Count == 0 && r.NegativeSymbol == null &&
    r.Degree == LaurentPolynomial.Variable);
var identity = selector.Classes(limit: 100).Items.Single(c =>
    c.Class.OrthogonalClass.Positive.Partition.Count == 3 &&
    c.Class.OrthogonalClass.Positive.Partition.All(p => p == 1));
var point = selector.Representative(row.Id, identity.Id, 3,
    new Dictionary<string, Rational> { ["c"] = new(1, 2) }, [1]);
Console.WriteLine(OrdinaryCharacterSelector.GSOOdd(1, 3).Specialize(point).Value);
// -3
```

The [package-only example](examples/GOOddValues/Program.cs) runs both
names and a mixed nonuniform value. SO(3)'s native identity label is
`11`; its vector partition is [1,1,1]. The API follows this
existing A1 convention.

The algorithm is arbitrary rank. Metadata counts accept
arbitrary-precision odd prime powers on the selected residue branch.
Marked evaluation inherits SO's characteristic bound 2⁵³−1, while field
sizes may have arbitrary precision; reduced cyclotomic conductors fit
Int32 and the complete expansion budget is explicit. Exact fixtures
cover catalogs through rank four, every symbolic pair in ranks one and
two, and selected mixed/nonuniform cases in ranks three and four.
Independent checks use the full S4×C2 table, direct-product mass
identities and nonprime-field scalar phases. Even-dimensional
similitudes and disconnected orthogonal components remain separate.

### Even-dimensional GSO fixed-multiplier classes

`GSOClassCatalog(2 * n, wittSign, multiplierSquareClass, qMod4)`
opens proper similitude Jordan families for n ≥ 2 at odd q. The Witt
sign is +1 for split and −1 for nonsplit. The square class and odd
residue are explicit. `ClassTypes` is lazy; `Classes` pages the same
sequence and `Class(id)` replays a native GSO class ID. Branch and
semisimple filtering preserve the original IDs and ordering.

A square multiplier uses g=c h with c in F_q and h an existing marked
`SOEvenJordanClass`. Its free primaries describe h. A nonsquare
multiplier uses primaries of g paired by x↦mu/x, with c²=mu and
c^q=−c. An occupied quadratic return is an `SOEvenBlock` over F_(q²).
Its rank is measured on one root space: it occupies twice that rank
in the ambient GSO rank. Its Witt form and connected rational labels
are retained.

`ClassInfo(soClass, fullScalarOrder)` normalizes a square profile.
For a nonsquare profile use `ClassInfo(primary, exchanged,
fullScalarOrder, orientation)`. Both routes copy the primary
collection and normalize one common diagonal action on the rational
fixed-space labels. `RationalMarks` and `Representatives` retain the
ordered tuples; the two very-even proper orientations stay distinct.
`FullScalarOrder` is the stabilizer under scalar negation in full GO.
`ScalarOrder` is the stabilizer in GSO and can be one when the full
order is two, because negation exchanges proper orientations.

`Class.ClassMultiplicity`, `ClassCountFormula`, `ClassCount(q)` and
`Specialize(q)` count classes at **one fixed multiplier**. The family
`Multiplicity` and `MultiplierBranchClassCount(q)` additionally sum
over the (q−1)/2 multipliers in that square class, as in the common
selector protocol. `CentralizerOrder` is the full rational centralizer
inside GSO; `ClassSize` uses the full order (q−1)|SO|. `ClassExists(q)`
applies the exact orbit-capacity and scalar-stratum conditions.

```csharp
using Chevie;

var catalog = new GSOClassCatalog(4, -1,
    MultiplierSquareClass.Nonsquare, qMod4: 1);
Console.WriteLine(catalog.ClassCount(9)); // 82
var returned = catalog.ClassInfo([], new SOEvenBlock(1, -1, "11"),
    fullScalarOrder: 2);
returned.ValidateRepresentative(9, new Dictionary<string, Rational>
{
    ["mu"] = new(1, 8),
    ["c"] = new(1, 16)
});
Console.WriteLine(returned.FullScalarOrder); // 2
Console.WriteLine(returned.ScalarOrder);     // 1
```

`ValidateRepresentative` requires precisely `mu`, `c`, then the free
names x1,x2,… in `Inputs`. Values are exact multiplicative phases in
turns. It checks base/quadratic root conditions, signed Frobenius
returns, disjoint full orbits and the decorated scalar stabilizer.
No finite-field coordinates are recovered. Counts accept
arbitrary-precision odd prime powers; marked validation retains the
source characteristic bound 2⁵³−1 without imposing a bound on q.

The [package-only example](examples/GSOClasses/Program.cs) runs both
Witt forms and multiplier branches, distinct very-even labels and
native ID replay. Exact fixtures compare complete ordered metadata
in dimensions 4–10 on both odd residues. Independent small GL2-pair
quotients, nonprime q=9 inventories and symbolic class-mass identities
check normalization. The class algorithm is arbitrary rank. The
[ordinary character catalogs](#even-dimensional-gso-character-catalogs)
use these same native class IDs. Dimension two has a separate native
plane selector and is outside these class IDs.

### Even-dimensional GSO character catalogs

`OrdinaryCharacterSelector.GSOEven(n, wittSign, qMod4)` or
`new GSOCharacterCatalog(2 * n, wittSign, qMod4)` opens the ordinary
GSO catalogs for n ≥ 2 at odd q. The Witt sign is +1 for split and
−1 for nonsplit. `Characters` pages native families with exact generic
degrees, counts, fixed symbols, input moduli and Clifford labels.
`Character(id)` replays a native character ID. `Classes` and `Class(id)`
reuse the existing proper similitude class engine across both multiplier
square classes; `ClassCatalog(branch)` retains counts per fixed multiplier.
Character-family multiplicities include their compressed omega choices.
Class-family multiplicities include all (q−1)/2 multipliers in their
square class, and the selector's `ClassCount(q)` sums both branches.

`GSOCharacterFamily.Restriction` contains the actual ordered SO
constituents. `Orthogonal` is its first row and retains the existing
fixed-factor character indices, beta sets, spinor twist and embedding
mark. A two-constituent restriction has one `GSOExtension.Induced` lift.
Its degree is the sum of the two SO degrees. A one-constituent restriction
has `Marked` and `QuadraticTwist` lifts, in that order; the latter tensors
by the quadratic character of the multiplier. Very-even embeddings keep
their separate native IDs. `GraphAction` records whether an outer
isometry fixes the connected row, exchanges its proper embeddings or
exchanges its multiplier lifts. GO induction and outer values use a
separate group convention.

`Inputs` lists k1,k2,… followed by `omega`, of compressed modulus
(q−1)/2. The two extension labels account for the other multiplier
choice; an induced lift has multiplier-twist stabilizer two.
`Coordinates` instead describes the full coupled character relations:
omega has modulus q−1, and a unitary generator of primary size m
satisfies generator^(q^d+1)=omega^m. `MultiplierPowers` records m.
These relations make the original, unreduced determinant starts part
of the marked input. Independently reducing each displayed cyclic
coordinate can change its multiplier phase.

`ValidateParameters(id, q, exponents)` checks full disjoint reciprocal
orbits and the field branch. `Representative` copies the supplied
integer exponents, including omega last; a reopened catalog can replay
the immutable snapshot. The representative exposes the positive integer
`Degree` without preparing a class value.

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.GSOEven(2, -1, qMod4: 1);
Console.WriteLine(selector.CharacterCount(9)); // 664
var row = selector.Characters(limit: 1000).Items.Single(r =>
    r.Extension == GSOExtension.Induced &&
    r.Orthogonal.Positive?.Rank == 1 && r.Orthogonal.Positive.WittSign == 1 &&
    r.Orthogonal.Negative?.Rank == 1);
Console.WriteLine(row.Restriction.Count);       // 2
Console.WriteLine(row.Degree.Evaluate(9));      // 82
var point = selector.Representative(row.Id, 9, [0]);
Console.WriteLine(new GSOCharacterCatalog(4, -1, 1).Representative(point).Degree);
// 82
```

The [package-only example](examples/GSOCharacters/Program.cs) covers
both Witt forms, Clifford restrictions, coupled unitary coordinates and
unreduced mark replay. Exact source fixtures compare 9,520 ordered
families and 40,408 mark sets in dimensions 4–10 on both odd residues.
Independent degree inventories use the split tensor quotient
(GL2(q) × GL2(q))/F_q^× and the nonsplit Hermitian quotient
GL2(q²)/U1, including q=9 and 27. Exact degree-square sums and equality
of character/class counts check completeness on the tested domains.
Identical fixture payloads are shared while retaining every source query.

The algorithms accept arbitrary rank in this vector domain. Counts
accept arbitrary-precision odd prime powers, including large
characteristics. Marked representatives retain the source characteristic
bound 2⁵³−1; q can still have arbitrary precision. Dimension two uses the
separate native plane selector. The following section describes class-value
localization. The GO, PSO and PGO catalogs follow below.

### Even-dimensional GSO ordinary values

`Expression(characterId, classId)` localizes a native row on a selected
GSO class. `Expression(characterId, suppliedClass)` uses the same engine
on a `GSOJordanClass` without traversing the class catalog.
Both Witt forms and both multiplier square classes retain their exact
proper orientation, coupled rational labels and connected extension.

On a square multiplier, write g=c h. The free class primaries describe
h, and the SO expression supplies the value on h. An induced GSO row
sums its two ordered SO restrictions. The determinant arguments acquire
their scalar powers of c, and the final argument is the actual
multiplier mu=c². On a nonsquare multiplier, the free primaries describe
g and use x↦mu/x. The exchanged orthogonal return is over F_(q²).
Its local Green trace, exchange normalization and complement spinor lift
supply the nonuniform terms. An induced row vanishes on this coset.
`Marked` and `QuadraticTwist` lifts have opposite nonsquare-coset values.

Each `GSOCharacterTerm` exposes an exact `Coefficient`, formal
`Arguments` in determinant order with mu last, and ordered fixed
`Powers`. The catalog's residue modulo four resolves the quadratic
minus-one sign. `ExpressionPage` preserves the full native term order,
family IDs and degree. `maximumTerms` bounds the complete expansion
and matching sum; a small page size does not truncate the calculation.

`Specialize(q, eigenvalues, exponents)` checks both marked domains,
including a zero expression, and returns the positive degree, exact
cyclotomic value and ordered contributions. Eigenvalue inputs are the
original rational multiplicative turns under the exact names in
`Class.Inputs`: mu, c, then x1,x2,… .
The original integer exponents follow `Character.Inputs`, with omega
last. Coupled unitary periods retain their multiplier phases.

`Representative(characterId, classId, q, eigenvalues, exponents)`
copies and validates both sets of marks without preparing a character
sum. `Specialize(point)` replays this immutable pair in the same or an
identical reopened catalog. Scalar roots, rational orientations and
unreduced starts remain part of the supplied lift.

```csharp
using Chevie;

var selector = OrdinaryCharacterSelector.GSOEven(2, -1, qMod4: 3);
var row = selector.Characters(limit: 1000).Items.Single(r =>
    r.Extension == GSOExtension.Marked && r.Orthogonal.Positive?.Rank == 2 &&
    r.Degree == LaurentPolynomial.Variable.Pow(2));
var column = selector.Classes(limit: 1000).Items.Single(c =>
    c.Class.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
    c.Class.Exchanged is { Rank: 1, WittSign: -1 } &&
    c.Class.FullScalarOrder == 2 && c.Class.Orientation == SOOrientation.Even);
var phases = new Dictionary<string, Rational> {
    ["mu"] = new(1, 2), ["c"] = new(1, 4)
};
var point = selector.Representative(row.Id, column.Id, 3, phases, [1]);
Console.WriteLine(selector.ExpressionPage(row.Id, column.Id, limit: 1)
    .Terms.Items.Single().Coefficient); // -1
Console.WriteLine(selector.Specialize(point).Value); // 1
```

The [package-only example](examples/GSOValues/Program.cs) also checks a
coupled unitary period and a nonzero D4 correction over q=9.
Exact differential fixtures cover 8,380 selected pairs in ranks 2, 3,
4 and 6 on both Witt forms and odd residues. Rank two includes every
symbolic pair; higher-rank fixtures focus on mixed classes and
nonuniform fixed factors. Independent regressions use the split GL2
tensor model, the nonsplit Hermitian model, the mod-two cuspidal trace
and a mixed complement-spinor calculation.

The algorithm accepts arbitrary rank n ≥ 2. Marked field sizes can have
arbitrary precision, with characteristic at most 2⁵³−1; the reduced
cyclotomic conductor must fit Int32. The general exchange recurrence
is checked through height four. These finite tests do not enumerate
all higher-rank tables. The full GO and PGO selectors also include
determinant-reversing components.

### Even-dimensional GO fixed-multiplier classes

`GOClassCatalog(2 * n, wittSign, multiplierSquareClass, qMod4)`
opens the full general orthogonal group at odd q, for n ≥ 1.
The Witt sign is +1 for split and −1 for nonsplit.
An optional `determinantSign` selects det(g)/mu^n = +1 or −1;
`semisimpleOnly` retains identity unipotence. Filters preserve the
IDs and order of the complete native class stream.

Counts are per **one fixed multiplier** in the selected square class.
`ClassCountFormula`, `ClassCount(q)` and `Class.Multiplicity(q)`
use that convention. `MultiplierBranchClassCount(q)` and
`GOClassFamily.Multiplicity` additionally include all (q−1)/2
multipliers in the branch. The group order is always
2(q−1)|SO±(2n,q)|. `CentralizerOrder` includes the full GO component
and multiplier image; `ClassSize` is the size in that full group.

`GOClassMark` has four explicit cases:

| Mark | Fixed-space data |
| --- | --- |
| `Square` | Two optional even spaces of h=g/c, with all connected labels and proper orientations |
| `SquareOuter` | Two odd spaces of h, including lines, with their coupled discriminant signs |
| `Nonsquare` | One optional even orthogonal return over F_(q²), retaining its Witt form |
| `NonsquareOuter` | One odd orthogonal return over F_(q²), including a quadratic-field line |

Square primaries describe h=g/c and use x↦1/x. Nonsquare primaries
describe g and use x↦mu/x. In both cases c²=mu, and the marked root
has its prescribed rational or quadratic Frobenius return.
`ClassInfo` accepts the typed fixed blocks for the chosen chart;
`SOOddBlock` records odd unipotent labels, including 1 for a line.
A supplied `SOEvenJordanClass` enters the proper square chart.
An even quadratic return of rank r consumes 2r ambient rank; an odd
return consumes 2r+1. Two odd square-chart spaces of ranks r and s
consume r+s+1, with the remaining rank supplied by the primaries.

`RationalMarks` records the common similitude orbit of the two fixed
spaces. The two odd-space discriminants change together. Full GO also
fuses both proper orientations when `FusedOrientations` is true.
`Representatives` retains the connected label tuples, including
very-even labels and the negative discriminant on an improper square
tuple. GSO retains its separately ordered proper classes.
`TypeName` is the canonical rooted-profile key. `ScalarOrder` is
one or two according to rational scalar negation of the decorated
class; `ScalarFiber` is (q−1)/ScalarOrder.

`Class(id)` replays native IDs within the same dimension, Witt form,
residue and filters. In dimensions at least four these IDs match the
common TypeScript selector exactly. Plane profiles use the same
versioned encoding; the source plane ordinary selector is separate.
`ValidateRepresentative(q, eigenvalues)` checks precisely mu, c,
then x1,x2,… from `Inputs`, as original rational multiplicative
turns. It checks full signed periods, disjoint trace orbits and the
declared decorated scalar stabilizer.

```csharp
using Chevie;

var catalog = new GOClassCatalog(4, determinantSign: -1);
Console.WriteLine(catalog.ClassCount(9)); // 11, per fixed square multiplier
var line = new SOOddBlock(0, "1");
var label = catalog.ClassInfo([new(1, 1, 1)], line, line, scalarOrder: 2);
label.ValidateRepresentative(9, new Dictionary<string, Rational> {
    ["mu"] = 0, ["c"] = 0, ["x1"] = new(1, 4)
});
Console.WriteLine(label.CentralizerOrder.Evaluate(9)); // 128
Console.WriteLine(label.ClassSize.Evaluate(9));       // 64800
var family = catalog.ClassTypes.Single(f => f.Class.TypeName == label.TypeName);
Console.WriteLine(catalog.Class(family.Id).Id == family.Id); // True
```

The [package-only example](examples/GOClasses/Program.cs) covers both
Witt forms, both improper multiplier branches and an odd quadratic
return. Exact fixtures compare 6,450 ordered families and 4,104 marked
lifts in ranks one through five, on both odd residues. Polynomial
class equations hold separately on all four multiplier/determinant
components. Independent checks use the two plane torus normalizers,
the split tensor and nonsplit Hermitian four-space models, trace-zero
pairs and the regular A1 quadratic return over a nonprime field.

Counts accept arbitrary-precision odd prime powers. Marked validation
retains the source characteristic bound 2⁵³−1. The algorithms accept
arbitrary rank; these finite tests cover dimensions 2–10. The following
section describes GO character catalogs.

### Even-dimensional GO character catalogs

`OrdinaryCharacterSelector.GOEven(n, wittSign, qMod4)` or
`new GOCharacterCatalog(2*n, wittSign, qMod4)` opens native ordinary
families for n ≥ 2 at odd q. Both Witt forms use the established
GSO degrees, determinant orbit validation and multiplier coordinates.
`Characters` pages families; `Character(id)` replays their exact
native IDs. `Classes`, `Class(id)` and `ClassCatalog` reuse the GO
class engine across both multiplier branches and determinant components.

The Clifford choices keep the connected multiplier lift and outer
determinant extension separate:

| `GraphAction` on a GSO row | GO choice | GSO restriction |
| --- | --- | --- |
| `Invariant` | `GOExtension.Positive` then `Negative` | One connected row |
| `Orientation` | One `Induced` label for each connected multiplier lift | Both proper embeddings, in even/odd order |
| `Multiplier` | One `Induced` label | The marked GSO lift and its quadratic multiplier twist |

`Connected` is the first GSO row. `Restriction` contains the
actual ordered GSO rows, while `OrthogonalRestriction` retains the
complete SO restriction with multiplicities. A multiplier graph pair
restricts to two copies of the same SO irreducible. An induced GSO
row instead already contains two ordered SO constituents; either
GO extension retains that restriction. `GraphOrbitSize` is one or
two, and `DeterminantTwistStabilizer` is two exactly for GO induction.
Connected multiplier stabilizers remain metadata of the GSO rows.

`Degree` is the sum of the connected restriction degrees.
`Multiplicity` includes the compressed omega choices for this fixed
Clifford label. `CharacterCount(q)` and `ClassCount(q)` count the
full GO group over all multipliers; fixed-multiplier class counts
remain on `ClassCatalog`.

`Inputs` lists the free determinant starts followed by omega, with
omega modulus (q−1)/2. `Coordinates` retains the full coupled GSO
relations: omega has modulus q−1, and a unitary generator of primary
size m satisfies generator^(q^d+1)=omega^m. `MultiplierPowers` records
m. `ValidateParameters` checks full disjoint orbits using the
original starts. `Representative` copies the starts and Clifford
labels; an identical reopened catalog can replay the immutable
character snapshot. No coordinate is silently reduced.

```csharp
using Chevie;

var catalog = OrdinaryCharacterSelector.GOEven(2, 1, qMod4: 1);
Console.WriteLine(catalog.CharacterCount(9)); // 524
Console.WriteLine(catalog.CharacterCount(9) == catalog.ClassCount(9)); // True
var row = catalog.Characters(limit: 1000).Items.Single(r =>
    r.Orthogonal.Positive == null && r.Orthogonal.Negative?.Rank == 2 &&
    r.Degree == (LaurentPolynomial)2);
Console.WriteLine(row.GraphAction); // Multiplier
Console.WriteLine(row.Restriction.Count); // 2
Console.WriteLine(row.OrthogonalRestriction[0].Id ==
    row.OrthogonalRestriction[1].Id); // True
var point = catalog.Representative(row.Id, 9, [0]);
Console.WriteLine(catalog.Representative(point).Degree); // 2
```

The [package-only example](examples/GOCharacters/Program.cs) also
covers the four ordered quotient characters, both Witt forms and
unreduced unitary starts. Exact source fixtures compare 10,568 ordered
families and 45,900 marked parameter sets in dimensions 4–10.
Independent complete degree inventories use
(GL2(q) × GL2(q))/F_q^× with inverse-transpose swap, and
GL2(q²)/U1 with q-Frobenius, including q=9. Exact polynomial
degree-square sums equal the full GO order; character counts agree
with the separate class inventory.

The catalog algorithms accept arbitrary n ≥ 2. Counts accept
arbitrary-precision odd prime powers; marked characteristic is at
most 2⁵³−1. The source common ordinary selector treats planes through
a separate entry point. These finite comparisons cover ranks 2–5.
[Ordinary GO values](#even-dimensional-go-ordinary-values) use these same catalogs.

### Even-dimensional GO ordinary values

The same GO catalog evaluates arbitrary supplied `GOJordanClass` inputs
or selected native class IDs. `Expression(characterId, label)` returns
the supplied-class engine; `Expression(characterId, classId)` retains
both selected families. `ExpressionPage` pages the complete ordered
terms with the same `NextOffset` and budget convention as GSO.
Both Witt forms, n ≥ 2, both multiplier square classes and both
relative determinant components use one entry point.

Connected traces reuse GSO values. Graph induction sums the two
connected evaluations, transporting the class frame on a nonsquare
orientation orbit. An induced row is zero on improper components;
specialization still checks every class and character condition.
Square improper values use the ordered odd-total-defect transform on
the two odd fixed spaces. Nonsquare improper values average the
remaining return-field Green cycles after assigning the marked
slots, with the original split fork, multiplier and quadratic
phases. Nonuniform columns retain their rational local-system marks.

`GOCharacterTerm` keeps an exact polynomial `Coefficient`, formal
`Arguments` in determinant/omega order, and fixed `Powers`.
The selected odd residue resolves the quadratic sign of −1 while
preserving native term order. `Specialize` evaluates all phases in
exact cyclotomic arithmetic. `Representative` owns both native IDs,
the original named class turns and unreduced dual starts; an identical
reopened catalog replays the marked pair.

```csharp
using Chevie;

var catalog = OrdinaryCharacterSelector.GOEven(2, 1, qMod4: 1);
var row = catalog.Characters(limit: 1000).Items.Single(r =>
    r.Extension == GOExtension.Positive &&
    r.Connected.Extension == GSOExtension.Marked &&
    r.Orthogonal.Positive?.Rank == 2 && r.Orthogonal.Negative == null &&
    r.Degree == LaurentPolynomial.Variable.Pow(2));
var reflection = catalog.ClassCatalog(determinantSign: -1)
    .ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"));
var values = new Dictionary<string, Rational> {
    ["mu"] = Rational.Zero, ["c"] = Rational.Zero };
var exact = catalog.Expression(row.Id, reflection).Specialize(9, values, [0]);
Console.WriteLine(exact.Degree); // 81
Console.WriteLine(exact.Value); // 9
```

The [package example](examples/GOValues/Program.cs) also selects the
class ID, pages terms and replays a nonsquare multiplier twist.
Independent checks use the split tensor and nonsplit Frobenius
Steinberg extensions, the four determinant/multiplier quotient
characters, maximal-isotropic-plane inductions over q², and coupled
unitary periods at q=9 and 27. Exact TypeScript fixtures compare
symbolic coefficient arrays, argument trees, marked values and
ordered windows through ranks 2–6, including cuspidal D₄ and
very-even graph cases.

The algorithms accept arbitrary n ≥ 2. The finite comparisons above
bound the tested ranks. Marked fields retain characteristic ≤ 2⁵³−1;
a reduced cyclotomic conductor must fit Int32. `maximumTerms`
bounds the complete Fourier and matching expansion before paging.

### Even-dimensional PSO ordinary values

`OrdinaryCharacterSelector.PSOEven(n, wittSign, qMod4)` uses the rational
adjoint group GSO±(2n,q)/F_q^× of order |SO±(2n,q)| for odd q and n ≥ 2.
Choose +1 for the split form or −1 for the nonsplit form. The image
SO±(2n,q)/{±I} has index two. Filtering `ClassCatalog` to square
multipliers selects the classes inside this image under **adjoint**
conjugacy. Use [`PSOImageEven`](#finite-image-of-even-so) for the
image’s own conjugacy classes and irreducible characters.

`PSOClassCatalog(2*n, wittSign, qMod4)` preserves the two proper
orientations unless scalar negation exchanges them. In that case
`FusedOrientations` is true and `Lifts` contains the even and odd GSO
families in order. The native label records `FullScalarOrder`, the
stabilizer in GO. The proper stabilizer `ScalarOrder` controls the
fiber of (q−1)/ScalarOrder GSO classes and divides the GSO class size.

For example, the nonsplit four-space over F₉ has a nonsquare return
whose two proper orientations project to one class. The Steinberg
character has degree 81 and value −1 there.

```csharp
using Chevie;

var pso = OrdinaryCharacterSelector.PSOEven(2, wittSign: -1, qMod4: 1);
var row = pso.Characters().Items.Single(r =>
    r.Degree == LaurentPolynomial.Variable.Pow(2) && r.Lift.Extension == GSOExtension.Marked);
var column = pso.ClassCatalog(MultiplierSquareClass.Nonsquare)
    .ClassTypes.Single(c => c.Class.FusedOrientations);
var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16) };
var point = pso.Representative(row.Id, column.Id, 9, turns, []);
var value = pso.Specialize(point);
Console.WriteLine(string.Join(", ", column.Lifts.Select(f => f.Class.Orientation))); // Even, Odd
Console.WriteLine(value.Degree); // 81
Console.WriteLine(value.Value); // -1
```

The selector keeps each GSO lift’s ordered restriction to SO and its
connected Clifford choice. The same [scalar equation](#even-dimensional-pgo-ordinary-values)
determines the multiplier exponent for PSO and PGO. `ExpressionPage`
uses the common `PGOCharacterTerm` format and retains the original
proper frame. `SpecializeLift` checks a supplied GSO character on the
whole rational center before evaluating it. The [package example](examples/PSOSelection/Program.cs)
compares both proper lifts and replays the marked point.

Counts accept arbitrary-precision odd prime powers on the selected
residue. Marked values require characteristic at most 2⁵³−1 and
reduced cyclotomic conductors that fit `Int32`. The complete expansion
budget applies before paging. Exact reference comparisons cover
ranks 2–4 in both forms and both odd residues.

### Finite image of even SO

Use `OrdinaryCharacterSelector.PSOImageEven(n, wittSign, qMod4)` for
SO±(2n,q)/{±I} at odd q and n ≥ 2. Choose +1 for split or −1 for
nonsplit, and 1 or 3 for the residue of q modulo four. This group
has order |SO±(2n,q)|/2. Its classes use SO conjugacy and identify a
lift with its negative. The [rational adjoint group](#even-dimensional-pso-ordinary-values)
also conjugates by nonsquare similitudes, which can join distinct
classes of the image.

In split dimension four over F₃, the two proper classes with Jordan
partition [3,1] distinguish the two ordered constituents. Neither class
needs a free eigenvalue mark.

```csharp
using Chevie;

var image = OrdinaryCharacterSelector.PSOImageEven(2, wittSign: 1, qMod4: 3);
var adjoint = OrdinaryCharacterSelector.PSOEven(2, wittSign: 1, qMod4: 3);
Console.WriteLine(image.ClassCount(3));   // 14
Console.WriteLine(adjoint.ClassCount(3)); // 25

var rows = image.Characters(limit: 64).Items.Where(r => r.Lift.Constituent != null);
var classes = image.Classes(limit: 64).Items.Where(c =>
    c.Lift.Class.Positive?.Partition.SequenceEqual([3, 1]) == true);
var turns = new Dictionary<string, Rational>();
foreach (var row in rows)
    Console.WriteLine(string.Join(", ", classes.Select(c =>
        image.Specialize(row.Id, c.Id, 3, turns, []).Value)));
// -1, 2
// 2, -1
```

`Character(id).Lift` retains the SO symbols, frame and constituent.
The action of −I is trivial exactly when
`ScalarOffset(q) + ScalarWeights·k` is even. The row fixes the parity
of each free exponent in `QuadraticSigns`. Supply only the SO starts
and the named class turns `x1`, `x2`, … in the selected frame.
`SpecializeLift` accepts either validated SO representative after
checking the scalar character, including on zero traces.

`FullScalarOrder` measures whether negation preserves the decorated
spectrum. When it exchanges the two proper orientations, the catalog
keeps the even frame, sets `FusedOrientations` and reports a proper
`ScalarOrder` of one. The image class has size
`Lift.ClassSize / ScalarOrder`. The [package example](examples/PSOImageSelection/Program.cs)
also checks the opposite lift, replays a marked point and reads a term page.

Counts use arbitrary-precision prime powers. Marked values retain
the SO characteristic bound 2⁵³−1 and the `Int32` limit on reduced
cyclotomic conductors. The default 100,000-term budget applies to
the complete SO expansion before paging.

### Finite image of even O

Use `OrdinaryCharacterSelector.POImageEven(n, wittSign, qMod4)` for
O±(2n,q)/{±I} at odd q and n ≥ 2. This group has order |O±(2n,q)|/2.
It contains the [proper image](#finite-image-of-even-so) with index
two and has index two in [rational PGO](#even-dimensional-pgo-ordinary-values).
Conjugacy takes place in O. A square-multiplier filter on PGO would
still permit conjugation by nonsquare similitudes.

`Lift` identifies the canonical O family. Negating a lift exchanges
the +1 and −1 spaces with their rational labels and discriminants,
and adds half a turn to each free root. `ScalarOrder` is two when
the marked O class is fixed by negation and one otherwise. Its
projective class size is `Lift.Class.ClassSize / ScalarOrder`.
`FusedOrientations` records the merging of proper frames in O.

The character catalog keeps the O rows on which −I acts trivially.
`QuadraticSigns` specifies the parity of each free exponent, with
+1 for even and −1 for odd. Both signs of each descending extension
remain available. In split dimension four over F₉ the free pairs
{±1/8} and {±3/8} exchange under negation. An induced row with two
odd starts gives eight ordered terms.

```csharp
using Chevie;

var image = OrdinaryCharacterSelector.POImageEven(2, wittSign: 1, qMod4: 1);
var row = image.Characters(limit: 64).Items.Single(r =>
    r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] &&
    r.QuadraticSigns is [-1, -1]);
var column = image.Classes(limit: 64).Items.Single(c =>
    c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] &&
    c.ScalarOrder == 2);

var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(3, 8) };
var point = image.Representative(row.Id, column.Id, 9, roots, [1, 3]);
var trace = image.Specialize(point);
Console.WriteLine(trace.Terms.Count); // 8
Console.WriteLine(trace.Value);       // 4
```

`Expression` returns the exact symbolic trace. `ExpressionPage`
reads its terms in native order. `SpecializeLift` accepts either
validated O lift and checks the central character even for a zero
trace. The [package example](examples/POImageSelection/Program.cs)
checks the negative lift and replays the immutable point.

Counts accept arbitrary-precision field sizes. Marked evaluation
requires characteristic at most 2⁵³−1 and reduced cyclotomic
conductors fitting `Int32`. The default `maximumTerms` of 100,000
applies to the complete expansion before paging.

### Even-dimensional PGO ordinary values

`OrdinaryCharacterSelector.PGOEven(n, wittSign, qMod4)` opens the full
rational quotient GO±(2n,q)/F_q^× for n ≥ 2 over odd fields. Use +1
for split and −1 for nonsplit. The group order is 2|SO±(2n,q)|.
The [finite isometry image](#finite-image-of-even-o) has index two
and occupies the square multiplier branch.

`PGOClassCatalog(2*n, wittSign, qMod4)` includes both multiplier
branches and both relative determinant components. A filtered
`ClassCatalog` view preserves the same native IDs. A scalar stabilizer
of order s gives (q−1)/s GO classes over one PGO class. The projective
class size is the GO class size divided by s. The `Lift` of each family
keeps its GO replay ID and the complete rational marks, including
very-even orientations. `ClassInfo` projects a supplied `GOJordanClass`
directly.

Character inputs are the free determinant starts k in marked orbit
order. `QuadraticSigns` gives +1 for even starts and −1 for odd starts.
The scalar condition determines the unreduced multiplier exponent

```text
omega = −(ScalarOffset(q) + ScalarWeights · k) / 2.
```

The offset includes the normalized negative space and spinor twist.
The connected Clifford choices already account for the quadratic
multiplier twist. In particular, shifting a unitary start by its torus
period can change the selected lift. `ExpressionPage` keeps the
dependent multiplier argument, weights and constant on each term.

This nonsplit four-space example uses a determinant-reversing class at
q = 9. Its two phases are x₁²/μ and μ/x₁², a pair of inverse tenth roots.

```csharp
using Chevie;

var pgo = OrdinaryCharacterSelector.PGOEven(2, wittSign: -1, qMod4: 1);
var row = pgo.Characters(limit: 100).Items.Single(r =>
    r.Lift.Orthogonal.Positive?.Rank == 1 && r.Lift.Extension == GOExtension.Positive &&
    r.Lift.Connected.Extension == GSOExtension.Marked &&
    r.Orbits is [{ Sign: -1, Degree: 1 }] && r.QuadraticSigns[0] == 1);
var column = pgo.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1)
    .ClassTypes.Single(c => c.Class.ScalarOrder == 1 && c.Class.Lift.Primary is [{ Sign: -1 }]);
var turns = new Dictionary<string, Rational> {
    ["mu"] = new(1, 8), ["c"] = new(1, 16), ["x1"] = new(1, 80) };
var point = pgo.Representative(row.Id, column.Id, 9, turns, [2]);
var exact = pgo.Specialize(point);
var z = Cyclotomic.RootOfUnity(10);
Console.WriteLine(exact.Degree); // 82
Console.WriteLine(point.MultiplierExponent); // -1
Console.WriteLine(exact.Value == z + z.Conjugate()); // True
```

`Representative` copies the original inputs for immutable replay.
`SpecializeLift` accepts an existing `GORepresentative` and checks
triviality on the whole scalar center, including for zero traces.
The [package example](examples/PGOSelection/Program.cs) also transports
the rational scalar lift. Scaling by a sends μ to a²μ and c to ac.
Nonsquare primaries scale with g, while square primaries describe g/c
and stay fixed.

The selector uses the named vector frame and the full GO engine.
Counts accept arbitrary-precision odd prime powers on the declared
residue. Marked inputs retain the characteristic bound 2⁵³−1 and
each reduced cyclotomic conductor must fit Int32. The expansion
budget applies before paging. Exact reference checks cover ranks 2–4
in both Witt forms and both odd residues.

### Even-dimensional O class catalogs

`OEvenClassCatalog(2*n, wittSign, qMod4)` describes the full isometry
group O±(2n,q) for n ≥ 2 and odd q. Choose +1 for the split form or
−1 for the nonsplit form, and 1 or 3 for q modulo four. The catalog
lists proper classes first, then determinant-reversing classes.

* `OEvenJordanClass.Proper` keeps one SO class or a pair of classes
  exchanged by determinant reversal. `ConnectedClasses` lists the
  even frame before the odd frame. This includes very-even labels
  and pairs with neither +1 nor −1 as an eigenvalue.
* `OEvenJordanClass.Outer` has two odd-dimensional fixed spaces.
  Supply the discriminant sign on the −1 space. The Witt form,
  residue and signed reciprocal factors determine the other sign.
  A common similitude can reverse both signs. The two O classes
  remain separate.

In the split four-space over F₃, two very-even SO classes give one
proper O class. Each discriminant choice for a reflection gives a
class of size 12.

```csharp
using Chevie;

var group = new OEvenClassCatalog(4, wittSign: 1, qMod4: 3);
Console.WriteLine(group.ClassCount(3)); // 25
var pair = group.ClassInfo([], new SOEvenBlock(2, 1, "11,2"));
Console.WriteLine(string.Join(" / ", pair.ConnectedClasses
    .Select(c => c.Positive!.UnipotentLabel))); // 11,2 / 2,11

var reflection = group.ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"),
    negativeDiscriminantSign: 1);
Console.WriteLine(reflection.PositiveDiscriminantSign); // -1
Console.WriteLine(reflection.ClassSize.Evaluate(3)); // 12
```

`Classes(offset, limit)` pages the symbolic families. The optional
`determinantSign` and `semisimpleOnly` filters preserve their replay
IDs. `Specialize(q)` streams the nonempty families with exact counts,
and `ClassCount(q)` sums those counts using arbitrary-precision q.
`ClassInfo` also accepts a supplied `SOEvenJordanClass` in either
frame. The [package example](examples/OEvenClasses/Program.cs)
checks ID replay and validates a free reciprocal pair in rational turns.

### Even-dimensional O character catalogs

`OrdinaryCharacterSelector.OEven(n, wittSign, qMod4)` opens both
catalogs of O±(2n,q) for odd q and n ≥ 2. The constructor
`OEvenCharacterCatalog(2*n, wittSign, qMod4)` takes the vector
dimension. Use `Character(id)` and `Class(id)` to replay a family
in the same form and residue.

* A graph-invariant SO row has two extensions, `Positive` then
  `Negative`, related by the determinant character. When both
  fixed symbols are nondegenerate, each SO constituent keeps
  its own pair of extensions.
* When both symbols are degenerate, counting an empty symbol as
  degenerate, determinant reversal exchanges the two SO frames.
  The single `Induced` row has twice the SO degree. Its `Restriction`
  lists the even frame first.

In split dimension four, the degenerate positive symbol with an
empty negative symbol gives the following degree-six row over F₃.

```csharp
using Chevie;

var group = OrdinaryCharacterSelector.OEven(2, wittSign: 1, qMod4: 3);
Console.WriteLine(group.CharacterCount(3)); // 25
var rows = group.Characters(limit: 64).Items;
var induced = rows.Single(r => r.Orthogonal.Positive?.IsDegenerate == true
    && r.Orthogonal.Negative == null);
Console.WriteLine(induced.Extension); // Induced
Console.WriteLine(string.Join(", ", induced.Restriction.Select(r => r.Orientation))); // Even, Odd
Console.WriteLine(group.Representative(induced.Id, 3, []).Degree); // 6
```

`Degree` and `Multiplicity` are exact polynomials in q. The method
`Multiplicity(id, q)` checks orbit availability and counts the
shared parameters of an induced pair once. Field sizes for counts
use `BigInteger`. A marked `Representative` takes one integer
per free dual orbit in `Inputs` order and preserves the supplied
exponents. The characteristic for marked inputs is at most 2⁵³−1.

The [package example](examples/OEvenCharacters/Program.cs) also
shows the four extensions over two ordered SO constituents and
replays a character with a free exponent.

### Even-dimensional O ordinary values

For odd q and n ≥ 2, `OrdinaryCharacterSelector.OEven(n, wittSign, qMod4)`
evaluates the marked characters of both Witt forms on either determinant
component. Pass a character ID and a class ID to `Expression`, or supply
an `OEvenJordanClass` from the [class catalog](#even-dimensional-o-class-catalogs).

On a proper class, the two extensions agree. An induced row sums the
two SO characters in frame order on a single class representative.
On a reversing class, induction gives zero and the two extensions
have opposite traces. The odd fixed spaces retain their rational
labels and discriminants throughout the Fourier and Green sums.

For example, the positive extension of the spinor twist of the
Steinberg character distinguishes the two reflection classes
of O⁺(4,9) by the discriminant of the reflecting line.

```csharp
using Chevie;

var group = OrdinaryCharacterSelector.OEven(2, wittSign: 1, qMod4: 1);
var rows = group.Characters(limit: 64).Items;
var row = rows.Single(r => r.Extension == OEvenExtension.Positive
    && r.Orthogonal.SpinorTwist && r.Degree == LaurentPolynomial.Variable.Pow(2));
foreach (var beta in new[] { 1, -1 })
{
    var reflection = group.ClassCatalog().ClassInfo([], new SOOddBlock(1, "11"),
        new SOOddBlock(0, "1"), negativeDiscriminantSign: beta);
    var trace = group.Expression(row.Id, reflection);
    var value = trace.Specialize(9, new Dictionary<string, Rational>(), []);
    Console.WriteLine($"{trace.Terms.Single().Coefficient} at 9 gives {value.Value}");
}
// q at 9 gives 9
// -q at 9 gives -9
```

`Terms` lists exact polynomial coefficients, ordered determinant
arguments and fixed quadratic powers. The selector applies the
quadratic sign of −1 for the chosen residue after collecting like
terms. `ExpressionPage` uses a zero-based offset. The default
`maximumTerms` of 100,000 bounds the full expansion and localization
independently of page size.

`Representative(characterId, classId, q, eigenvalues, exponents)`
copies the class turns under their exact names and retains the
integer exponents in input order. `Specialize(point)` returns the
degree, cyclotomic value and ordered contributions. Both marked
domains are checked even for zero traces. The characteristic must
be at most 2⁵³−1 and each reduced cyclotomic conductor must fit
`Int32`. The [package example](examples/OEvenValues/Program.cs)
also pages an induced row and replays a marked pair in a new catalog.

### Even SO classes and determinant orientation

`SOEvenClassCatalog(2 * n, wittSign)` supplies the split (+1) and
nonsplit (−1) SO vector groups in odd characteristic, for n ≥ 2.
`Classes` pages the rational Jordan families. `ClassInfo` normalizes a
supplied profile of `SpPrimary` factors and optional `SOEvenBlock`
labels at +1 and −1.

A very-even fixed block retains its two connected labels. A single
local reversal changes the SO orientation when no fixed partition has
an odd part. Reversing both fixed labels preserves it. When an odd
fixed part permits determinant compensation, `ConnectedLabels`
lists the equivalent tuples within the same proper SO class.
`Name` distinguishes the oriented classes and `OrthogonalName`
identifies their full isometry orbit.

```csharp
using Chevie;

var catalog = new SOEvenClassCatalog(8);
var block = new SOEvenBlock(2, 1, "11,2");
var aligned = catalog.ClassInfo([], block, block);
var reversed = aligned.OppositeOrientation();
Console.WriteLine(aligned.ConnectedLabels.Count);
Console.WriteLine(aligned.ComponentStabilizerOrder);
var formula = catalog.Expression([1, 3], reversed, ["eta", "psi"]);
Console.WriteLine(formula.Specialize(3, new Dictionary<string, Rational>(), [0, 0]).Value);
// 2
// 1
// -32
```

`OppositeOrientation` applies a determinant −1 conjugation. A unique
orientation is fixed. Otherwise the result is the other proper class.
An explicit orientation is required for a profile without fixed
spaces. Supplied orientations on occupied spaces must agree with
their connected labels. The local Witt signs, with the primary
multiplicities, must multiply to the ambient form.

The full centralizer uses `ComponentStabilizerOrder`.
`ComponentGroupOrder` records the semisimple centralizer instead.
Class multiplicities, capacities and class sizes remain exact
polynomials. Field-size counts accept arbitrary-precision odd prime
powers. Set `semisimpleOnly: true` to restrict the catalog.

`Expression` supplies a Deligne–Lusztig torus value. It uses the C#
type D fork word, ordered torus characters and the shared signed
character atoms. Both local determinant transports compose before
the ambient orientation is selected. Exact specialization accepts
named class turns and one exponent per torus cycle. Field sizes
can have arbitrary precision with characteristic ≤ 2⁵³ − 1.
Reduced cyclotomic conductors must fit `Int32`.

The class catalog supplies oriented torus values. The dual catalog below
supplies ordinary rows and their normalized expansion. Characteristic
two and other orthogonal isogenies have separate routes.

### Even SO dual symbols and Fourier expansion

`SOEvenCharacterCatalog(2 * n, wittSign)` pages ordinary dual families
for both Witt forms over odd fields, with n ≥ 2. A row retains the native
unipotent character index, ordered beta sets and free GL/GU partitions.
Two degenerate fixed symbols carry separate `Even` and `Odd` embeddings.
Two nondegenerate fixed symbols carry constituents 0 (+) and 1 (−).
The component group and the connected-label stabilizer are recorded
separately.

```csharp
using Chevie;

var catalog = new SOEvenCharacterCatalog(4);
var pair = catalog.Characters(limit: 64).Items.Where(r =>
    r.Positive is { Rank: 1, WittSign: 1 } &&
    r.Negative is { Rank: 1, WittSign: 1 }).ToArray();
Console.WriteLine($"{pair.Length} constituents, degree {pair[0].Degree.Evaluate(3)} at q = 3");
foreach (var row in pair)
{
    var correction = row.Expansion.Single(t => t.Defects.SequenceEqual(new[] { 2, 0 }));
    Console.WriteLine($"{row.Constituent}: {correction.Coefficient}");
}
// 2 constituents, degree 8 at q = 3
// 0: 1/2
// 1: -1/2
```

`Degree` and `Multiplicity` are exact polynomials. `Multiplicity(id, q)`
checks orbit supplies at arbitrary-precision odd prime powers.
`ValidateParameters` checks supplied dual exponents for full signed
Frobenius periods and disjoint reciprocal orbits. These marked checks
require characteristic ≤ 2⁵³ − 1, independently of the field-size count.
IDs replay within the same dimension, Witt form and catalog version.

`Expansion` contains the exact ordered rational Fourier/Jordan weights,
including the global induction sign, nonuniform heights or signed defect
pairs, factor-indexed cycles and reversed orthogonal frames. A negative-only
fixed chart also records its spinor twist. The two constituents above have
the same torus projection and opposite nonzero contributions on a cuspidal
SO(4) support. A torus projection alone would lose this distinction.
`maximumTerms`, default 100,000, bounds each requested expansion.

The exact catalog fixtures cover all dual families in ranks 2–4, all
normalized expansions in ranks 2–3 and selected rank-4 expansions.
Independent checks include degree-square sums and the two very-even
product classes.

### Even SO ordinary values on marked classes

Pass a character ID and an intrinsically marked `SOEvenJordanClass`
to the dual catalog's `Expression` method. The dimension and Witt
form must agree. This evaluates an ordinary irreducible on a complete
mixed Jordan profile, retaining both component and embedding marks.
The two constituents in the example have opposite nonuniform terms
on the same mixed class.

```csharp
using Chevie;

var catalog = new SOEvenCharacterCatalog(6);
var pair = catalog.Characters(limit: 200).Items.Where(r =>
    r.Positive is { Rank: 1, WittSign: 1 } &&
    r.Negative is { Rank: 1, WittSign: 1 } &&
    r.Factors is [{ Degree: 1, Sign: 1 }]).ToArray();
var label = new SOEvenJordanClass(6, 1, [new(1, 1, 1)], new(2, 1, "2,2(11)"));
var positive = catalog.Expression(pair[0].Id, label);
var negative = catalog.Expression(pair[1].Id, label);
var marks = new Dictionary<string, Rational> { ["x1"] = new(1, 6) };
Console.WriteLine(positive.Terms.Count(t => t.QuadraticMinusOne));
Console.WriteLine(positive.Specialize(7, marks, [1]).Value - negative.Specialize(7, marks, [1]).Value);
// 2
// -7
```

`Terms` records exact polynomial coefficients, ordered determinant
products and prescribed quadratic powers. `QuadraticMinusOne` keeps
(−1)^((q − 1)/2) symbolic. `Branches` exposes both residues when that
sign occurs. The principal terms use determinant-one transport of the
native connected labels. Nonuniform terms use the signed local defects,
including the nonsplit interval-character correction and spinor phases.
Changing an embedding transports its first torus character with it.

`Specialize` checks the class and dual orbits before evaluating the
complete expression, including a zero sum. Supply exactly the named
class phases and one integer exponent per free dual factor. The result
contains the degree, exact cyclotomic value and contributions in symbolic
order. Odd field sizes have arbitrary precision with characteristic
≤ 2⁵³ − 1. Reduced cyclotomic conductors must fit `Int32`.
Dense exact field arithmetic grows with the conductor.
The expression budget defaults to the catalog's `maximumTerms` and
can be set per call. Each row also retains its catalog Fourier budget.
Catalog and class constructors retain the canonical
vector frame rather than recognizing arbitrary root data.

The supplied-class route covers both Witt forms in every dimension
2n ≥ 4 over odd fields. Exact tests compare 3,678 ordered pairs in ranks
2–4, four rank-eight norm/embedding cases and their marked contributions
with the pinned TypeScript implementation. Independent regressions
recover the existing unipotent tables, distinguish very-even classes,
and retain nonzero mixed nonuniform corrections at both residues,
including q = 9. Field extensions of size 3¹⁰⁰ also exercise reduced
cyclotomic phases.

Characteristic two, other orthogonal isogenies and similitudes use
distinct routes.

### Even SO family selection and term pages

`OrdinaryCharacterSelector.SOEven(n, wittSign, qMod4)` opens the proper
SO vector group in dimension 2n, with n ≥ 2. Use Witt sign +1 for split
or −1 for nonsplit, and field residue 1 or 3 modulo four. The default
is split with residue 1. Both family streams remain compressed in q.

```csharp
using Chevie;

var picker = OrdinaryCharacterSelector.SOEven(3, qMod4: 3);
var pair = picker.Characters(limit: 200).Items.Where(r =>
    r.Positive is { Rank: 1, WittSign: 1 } &&
    r.Negative is { Rank: 1, WittSign: 1 } &&
    r.Factors is [{ Degree: 1, Sign: 1 }]).ToArray();
var column = picker.Classes(limit: 200).Items.Single(c =>
    c.Class.Positive is { Rank: 2, WittSign: 1, UnipotentLabel: "2,2(11)" } &&
    c.Class.Negative == null && c.Orbits is [{ Degree: 1, Sign: 1 }]);
var page = picker.ExpressionPage(pair[0].Id, column.Id, limit: 1);
Console.WriteLine($"q mod 4 = {page.QMod4}, {page.Terms.Items.Count} term");
var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 6) };
var firstPoint = picker.Representative(pair[0].Id, column.Id, 7, turns, [1]);
var secondPoint = picker.Representative(pair[1].Id, column.Id, 7, turns, [1]);
Console.WriteLine(picker.Specialize(firstPoint).Value - picker.Specialize(secondPoint).Value);
// q mod 4 = 3, 1 term
// -7
```

`Characters` and `Classes` use the shared zero-based pages and one-entry
lookahead. IDs match the pinned TypeScript selector and replay within
the same version, dimension, Witt form, field residue and catalog side.
The supplied-class catalog retains its existing independent IDs.
`Multiplicity(id, q)` accepts arbitrary-precision prime powers on the
selected branch and checks the exact orbit capacities. `Admits(q)`
tests the branch condition.

A class family exposes its canonical `Class`, reciprocal `Orbits`,
`TracePairs` and equivalent connected `Representatives`. These preserve
very-even orientation and simultaneous determinant compensation.
A character retains its native fixed symbols, component constituent
and embedding mark. `Representative` validates and snapshots one
exponent per free dual orbit and one named rational turn per free
class orbit. It preserves their declared order and chosen frame,
without Frobenius or inversion relabeling. Construction prepares no
character sum. The snapshot can be specialized through a reopened
identical selector.

`Expression` retains the complete supplied-class calculation in `Native`
and resolves the sign of −1 in its ordered `Terms`. `ExpressionPage`
uses the common term window and retains both families and `QMod4`,
including on an empty page. Changing the window reuses the last prepared
pair. The default `maximumTerms` is 100,000 for the full calculation;
page size leaves that budget unchanged. `Specialize` always evaluates
the whole sum and enforces the branch before pairing exact phases.
The supplied-class evaluation limits above also apply here.

Exact selector fixtures compare all families in ranks 2–4 and selected
rank-five families in both Witt forms and both residues. They include
1,156 symbolic pairs, term-page replay and 1,670 marked values.
An independent rank-five component projector isolates a nonzero
nonuniform SO(8) line-Levi contribution in SO(10), at both residues
and in both forms. Tests also exercise immutable representative replay
and field counts at q = 3¹⁰⁰. These finite checks are separate from
the algorithm's arbitrary-rank domain.

### Ordinary character coverage

| Group | Available | Scope and limits |
| --- | --- | --- |
| GL and GU | Primary family pages, exact counts, [term pages](#paging-symbolic-terms) and [marked values](#exact-gl-and-gu-values) | Explicit GL or GU dimension. Marked values require characteristic ≤ 2⁵³ − 1. |
| Special, projective and central type A | [Determinant family catalogs](#determinant-family-catalogs), [marked representatives](#marked-determinant-representatives), exact counts and [ordered character expressions](#determinant-character-expressions) with central phases and term pages | Named groups and explicit presentations. Automatic recognition from a based root datum remains open. |
| Sp in odd characteristic | [Reciprocal family pages](#reciprocal-orbit-catalogs), exact counts and centralizers, [symbolic values](#rational-jordan-classes-for-sp) and [exact specialization](#exact-sp-character-values) | Marked values require q ≤ 2⁵³ − 1. Symbolic expressions expose the full native terms or branches. |
| Sp in characteristic two | [Jordan catalogs](#characteristic-two-sp-catalog-foundations), exact degrees, multiplicities, epsilon/rational labels and centralizers; [ordinary values and term pages](#characteristic-two-sp-ordinary-values) | Arbitrary rank n ≥ 1 and powers of two of arbitrary precision. Nonprincipal terms and exact phases are retained; the complete expansion budget is explicit. |
| PSp and PGSp in characteristic two | [Native quotient catalogs and ordinary values](#characteristic-two-symplectic-quotients), exact term pages and scalar-lift replay | Arbitrary rank n ≥ 1 and arbitrary-precision powers of two. Both rational groups identify with Sp; PSp and PGSp lift charts remain distinct. |
| GSp in characteristic two | [Fixed-multiplier catalogs and ordinary values](#characteristic-two-gsp-multipliers-and-values), native replay IDs, exact term pages and independent omega | Arbitrary rank n ≥ 1; powers of two of arbitrary precision. Unique-root normalization preserves every epsilon/rational mark. |
| GSp in odd characteristic | [Ordinary character catalogs](#gsp-ordinary-character-catalogs), exact degrees, multiplier stabilizers, [fixed-multiplier Jordan classes](#gsp-fixed-multiplier-jordan-catalogs) and [ordinary marked values](#gsp-ordinary-values-on-marked-classes) | Arbitrary rank n ≥ 1; explicit odd field residue. [Native class replay, term pages and immutable marked points](#gsp-selector-replay-and-term-pages) retain both multiplier branches and nonuniform rows. |
| PGSp in odd characteristic | [Scalar-action classes, center-trivial character branches and ordinary marked values](#adjoint-pgsp-ordinary-values), with exact term pages | Full rational adjoint group, arbitrary rank n ≥ 1. Canonical decorated profiles and supplied lifts; finite-image PSp is distinct. |
| PSp in odd characteristic | [Finite-image catalogs and exact ordinary values](#finite-image-psp-ordinary-values), center-trivial individual Sp rows, decorated scalar strata and ordered term pages | Arbitrary rank n ≥ 1; order \|Sp\|/2. Individual Sp rational marks and ordered symbols remain distinct from PGSp fusion. |
| O and finite projective images in odd dimension at odd q | [Signed families, exact values, term pages and descent](#odd-dimensional-o-and-its-finite-images) | Arbitrary rank n ≥ 1. Both images use the determinant-one lift with separate group IDs. |
| GO/GSO in odd dimension at odd q | [Scalar class/character catalogs and ordinary values](#odd-dimensional-go-and-gso), native replay IDs and exact ordered term pages | Arbitrary SO rank n ≥ 1; explicit odd residue. Inputs use h and the actual scalar c in g=c h. Marked evaluation requires characteristic ≤ 2⁵³−1. |
| Spin and GSpin, odd q | [Free orbit profiles](#spin-and-gspin-orbit-profiles), [signed vector projections and lift fibers](#spin-vector-projections-and-lift-fibers), [Spin central fusion and finite image classes](#spin-center-and-finite-images), [Spin character spectra and descent](#spin-character-spectra-and-central-descent), [vector character values](#spin-vector-character-values) | Odd q, dimension ≥ 3. Spin, Ω, PΩ and finite half-spin images have character catalogs and vector-source values. Paired and faithful values and full rational half-spin cosets remain separate. |
| SO(2n + 1) in odd characteristic | [Reciprocal family pages](#reciprocal-orbit-catalogs), exact counts and centralizers, [ordinary marked values](#odd-so-character-values) including both nonuniform dual factors and spinor twists | Arbitrary supplied Jordan profiles and field sizes, with characteristic ≤ 2⁵³ − 1. Exact fixtures cover ranks one through four, six and eight. |
| Even-dimensional GSO at odd q | [Fixed-multiplier class catalogs](#even-dimensional-gso-fixed-multiplier-classes) and [ordinary character catalogs](#even-dimensional-gso-character-catalogs), [ordinary values](#even-dimensional-gso-ordinary-values), exact term pages and marked pair replay | Both Witt forms, n ≥ 2 and an explicit odd residue. Square/nonsquare branches, proper labels, Clifford lifts and nonuniform returns are retained. Characteristic ≤ 2⁵³−1; reduced cyclotomic conductor ≤ Int32. |
| Even-dimensional GO at odd q | [Fixed-multiplier class catalogs](#even-dimensional-go-fixed-multiplier-classes), full component marks, exact counts, centralizers, class sizes and native replay | Both Witt forms, n ≥ 1 and an explicit odd residue. Counts are per one fixed multiplier. Proper/improper classes and even/odd quadratic returns are distinct. |
| Even-dimensional GO characters at odd q | [Native Clifford catalogs](#even-dimensional-go-character-catalogs), [ordinary values](#even-dimensional-go-ordinary-values), exact degrees/counts, ordered GSO/SO restrictions and immutable pair replay with term pages | Both Witt forms, n ≥ 2, explicit odd residue. Multiplier lifts, determinant extensions and graph orbits remain distinct. |
| Even-dimensional PSO at odd q | [Proper adjoint classes, center-trivial characters and ordinary values](#even-dimensional-pso-ordinary-values) with ordered GSO lifts | Both Witt forms, n ≥ 2. Adjoint conjugacy includes both multiplier branches. |
| Finite image of even SO at odd q | [SO/{±I} classes, parity-marked characters and ordinary values](#finite-image-of-even-so) with exact SO lift replay | Both Witt forms, n ≥ 2. Only scalar negation identifies SO classes. |
| Finite image of even O at odd q | [O/{±I} classes, center-trivial characters and exact ordinary values](#finite-image-of-even-o), term pages and marked lift replay | Both Witt forms, n ≥ 2. Scalar orbits retain the O discriminant marks on reversing classes. |
| Even-dimensional PGO at odd q | [Scalar-quotient classes, center-trivial characters and ordinary values](#even-dimensional-pgo-ordinary-values) with exact term pages and immutable replay | Both Witt forms, n ≥ 2. The full rational quotient includes both multiplier branches and both relative determinant components. |
| Even O in odd characteristic | [Class catalogs](#even-dimensional-o-class-catalogs), [ordered SO restrictions](#even-dimensional-o-character-catalogs) and [ordinary values](#even-dimensional-o-ordinary-values) with term pages and exact marked replay | Both Witt forms, n ≥ 2, both determinant components and odd residues. Reversing classes retain both discriminants. |
| Even SO in odd characteristic | [Rational class catalogs and oriented torus values](#even-so-classes-and-determinant-orientation), [ordinary dual symbols and Fourier/Jordan expansions](#even-so-dual-symbols-and-fourier-expansion), [ordinary marked values](#even-so-ordinary-values-on-marked-classes), both Witt forms | Dimension 2n ≥ 4 at odd q. [Common selector IDs and term pages](#even-so-family-selection-and-term-pages) retain intrinsic representatives and nonuniform terms, with exact specialization. Field residue 1 or 3 is explicit. |

Ordinary SO selection in characteristic two, general tori, spin families and exceptional groups
remain outside this ordinary-value coverage.
The [unipotent tables](#tables-on-unipotent-classes)
have separate coverage.

## Rational Jordan classes for GL

Start with a `GLJordanClass`. The same label can serve as the input
to each calculation below.

| Desired value | Entry point | Additional input |
| --- | --- | --- |
| All unipotent character values on the class | [`UnipotentValues.GLOnClass`](#unipotent-characters-on-a-supplied-gl-class) | None |
| One Deligne–Lusztig value | [`GLDeligneLusztigExpression`](#formal-delignelusztig-values-for-gl) | Weyl word and one character name per cycle |
| One ordinary GL character value | [`GLCharacterExpression`](#ordinary-irreducible-characters-on-a-supplied-gl-class) | Ordered dual orbit labels and partitions |
| One ordinary PGL character value | [`PGLCharacterExpression`](#ordinary-pgl-characters-by-descent) | Dual row trivial on the center and the scalar stabilizer order of the GL lift |
| One irreducible restriction to SL | [`SLCharacterExpression`](#irreducible-restrictions-to-sl) | Dual row, relative class label and supplied phases and exponents at q |
| One ordered SL constituent | [`SLCharacterExpression.OrderedConstituent`](#ordered-sl-constituents) | SL labels, self-twist order and permutation, Whittaker index and determinant origin |
| One irreducible restriction on PSL | [`SLCharacterExpression.IrreduciblePSLValue`](#descent-from-sl-to-psl) | SL labels for an irreducible restriction trivial on the SL center |
| One ordered PSL constituent | [`OrderedSLCharacterExpression.SpecializePSL`](#ordered-psl-constituents) | Ordered SL row and a marked determinant-one lift |

Supply one name per Frobenius orbit of nonzero eigenvalues. Each
`GLPrimary` takes the name, the exact orbit length and the Jordan block
sizes at one eigenvalue. The orbit length times the sum of these sizes
gives the component's contribution to the dimension.

```csharp
using System;
using Chevie;

var label = new GLJordanClass(4, new GLPrimary("b", 2, 1), new GLPrimary("a", 1, 2));
Console.WriteLine(label.TypeName);
Console.WriteLine(label.CentralizerOrder.Evaluate(3));
Console.WriteLine(label.ClassSize.Evaluate(3));
Console.WriteLine(label.ClassMultiplicity.Evaluate(3));
// 1:[2] | 2:[1]
// 48
// 505440
// 6
```

Here `b` names an orbit of length two and `a` has a single block of size
two. In GL(4, 3) there are six classes of this type, each with 505,440
elements. `ClassMultiplicity` counts choices of distinct orbits up to
permutations of identical primary types. It vanishes if the field has
too few orbits.

`Primary` keeps the supplied order and copies each partition in nonincreasing
order. `TypeName` omits the names and sorts by degree, multiplicity and
partition. Names are formal and case-sensitive. Within the declared
extension fields, each tuple `(left, right, power)` in `OrbitConditions`
requires left ≠ F^power(right), where F(x) = x^q. These conditions
describe exact periods and disjoint orbits. The constructor checks the
names, block sizes and total dimension. The periods and disjointness
are conditions on the eigenvalues chosen to realize the label.

### Unipotent characters on a supplied GL class

`UnipotentValues.GLOnClass` accepts any `GLJordanClass` of positive
dimension, including semisimple and mixed classes. It returns one
`GLUnipotentColumn` in the same character order as `UnipotentValues.GL(n)`.
Use `RowPartitions` to identify a row and the zero-based indexer to
obtain its polynomial in q.

```csharp
using System;
using Chevie;

var mixed = new GLJordanClass(6, new GLPrimary("b", 2, 1, 1), new GLPrimary("a", 1, 2));
var column = UnipotentValues.GLOnClass(mixed);
Console.WriteLine(column.RowNames[3]);
Console.WriteLine(column[3]);
Console.WriteLine(column[3].Evaluate(3));
// 222
// q^2 + 1
// 10
```

In this example the degree-two orbit contributes four dimensions and
the size-two block contributes two. The character indexed by (2, 2, 2)
has value 10 on this class in GL(6, 3). For an orbit of degree d the
calculation uses the local GL Green functions at qᵈ. The trivial torus
character makes the result independent of the names and order of the
orbits. The original label remains available as `column.Class`, including
its conditions for realizing the class over a particular field.

### Formal Deligne–Lusztig values for GL

`GLDeligneLusztigExpression` computes R_T^GL(n)(θ) on one supplied
class. Write the torus as a word of zero-based adjacent transpositions.
The empty word gives the split torus. Supply one character name for
each cycle, in order of its least natural-weight index. Names may repeat.
`TorusCycles` lists the indices along Frobenius and `TorusDegrees` gives
their cycle lengths in the same order.

```csharp
using System;
using Chevie;

var mixed = new GLJordanClass(6, new GLPrimary("b", 2, 1, 1), new GLPrimary("a", 1, 2));
var value = new GLDeligneLusztigExpression(mixed, [0, 2, 4], ["chi", "psi", "eta"]);
var term = value.Terms[1];
var atom = term.Atoms[1];
Console.WriteLine(value.Terms.Count);
Console.WriteLine(term.Coefficient);
Console.WriteLine($"{atom.Character}(F^{atom.FrobeniusPower}({atom.Orbit}))");
Console.WriteLine(value.TrivialCharacterValue);
// 12
// q^2 + 1
// psi(F^1(b))
// 12*q^2 + 12
```

Here the three cycles have length two. The block at `a` can occupy any
one of them. Each remaining cycle can use either `b` or F(b), giving
3 × 2 × 2 terms. Multiply each coefficient by all its character atoms,
then sum the terms. Each atom records both the orbit degree and the
torus degree. Power zero denotes the chosen representative.

The expression retains the class and its orbit conditions. It assigns
cycles in the supplied primary order and expands Frobenius powers with
the last coordinate varying fastest. An empty sum means the value is
zero. `TrivialCharacterValue` replaces every atom by one while keeping
q symbolic. The default limit of 100,000 terms can be changed with
`maximumTerms`. Exceeding it raises an exception.

### Ordinary irreducible characters on a supplied GL class

`GLCharacterExpression` evaluates one irreducible row on a
`GLJordanClass`. Each `GLCharacterFactor` supplies a formal character
name, its exact dual Frobenius orbit length and a nonincreasing
partition. These row partitions label characters of the dual centralizer.
`GLPrimary` accepts Jordan block sizes in any order and sorts them.
Each side must independently fill the same dimension.

```csharp
using System;
using Chevie;

var label = new GLJordanClass(3, new GLPrimary("x", 1, 1, 1), new GLPrimary("y", 1, 1));
GLCharacterFactor[] row = [new("eta", 1, 1, 1), new("xi", 1, 1)];
var value = new GLCharacterExpression(label, row);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Terms[0].Coefficient);
Console.WriteLine(value.Terms[1].Coefficient);
var power = value.Terms[0].Arguments[0][0];
Console.WriteLine($"{value.Factors[0].Character}({power.Orbit}^{power.Exponent})");
// q^3 + q^2 + q
// q
// q + 1
// eta(x^2)
```

The two terms give **q η(x²) ξ(y) + (q + 1) η(xy) ξ(x)**. In each term,
multiply the powers in `Arguments[j]` and apply the character in
`Factors[j]` to that product. A `GLNormPower` takes the norm from
`OrbitDegree` to `NormDegree`, applies the indicated Frobenius power,
then raises the result to `Exponent`. Equal degrees give the identity norm.

The dual names must be distinct. `DistinctOrbitPairs` identifies pairs
of factors of the same degree that must represent disjoint dual orbits.
The class retains its own orbit conditions. All labels and q remain
formal. The default `maximumTerms` of 100,000 bounds the number of torus
choices and the total number of matched points before cancellation.
An empty term list represents zero.

### Ordinary PGL characters by descent

`PGLCharacterExpression` uses a GL lift of the class and a GL character
that is trivial on the center. `Lift` retains the original labels and
orbit conditions. The degree and ordered terms pass through unchanged.

```csharp
using System;
using Chevie;

var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
var value = new PGLCharacterExpression(label, [new GLCharacterFactor("eta", 2, 1)],
    scalarOrder: 2);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Terms.Count);
Console.WriteLine(value.Terms[0].Coefficient);
Console.WriteLine(value.ScalarModulus);
value.ValidateCharacterExponents(3, [2]);
// q - 1
// 2
// -1
// q - 1
```

This cuspidal row has value −η(b) − η(F(b)). The declared `ScalarOrder`
is the order of the base-field scalars preserving the lifted spectrum
together with its Jordan partitions. It must divide n. Its realization
depends on the eigenvalues and remains a condition on the formal lift.
It contributes no multiplier to the value.

Multiplying a lift by a common scalar c multiplies argument j by
c raised to the sum of the parts of the jth dual partition. These are
the entries of `ScalarWeights`. Thus the value is independent of the
lift whenever the weighted sum of the dual exponents is zero modulo
`ScalarModulus` (q − 1).

For a supplied prime power q, `ValidateCharacterExponents` checks the
dual periods, disjointness and this congruence in factor order. The
example accepts exponent 2 at q = 3. Exponent 1 fails the central
condition. The method assumes q is a prime power and leaves the
expression symbolic. The class orbit conditions and the actual scalar
stabilizer of the lift remain the caller’s responsibility.

### Irreducible restrictions to SL

Use `SLCharacterExpression` for a GL character that remains irreducible
on SL(n, q). Start with the GL class and dual row. The optional
`labelPower` selects an SL class relative to the chosen GL representative.

```csharp
using System;
using Chevie;

var label = new GLJordanClass(2, new GLPrimary("x", 1, 2));
var sl = new SLCharacterExpression(label, [new("eta", 2, 1)], labelPower: 1);
Console.WriteLine(sl.ClassSplittingIndex(3));
Console.WriteLine(sl.RestrictionIndex(3, [1]));
Console.WriteLine(sl.RestrictionIndex(3, [2]));
var value = sl.IrreducibleValue(3, phases: [0], exponents: [1]);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Terms[0].Coefficient);
// 2
// 1
// 2
// q - 1
// -1
```

The regular unipotent GL class contains two SL classes. Independently,
the GL row restricts to one character for exponent 1 and splits into two
for exponent 2. The following counts govern the choice of labels and
the descent to PSL.

| Quantity | What it counts | How it is used |
| --- | --- | --- |
| `ClassSplittingIndex(q)` | SL classes within a determinant-one GL class | The supplied `labelPower` lies between zero and this index minus one. |
| `RestrictionIndex(q, exponents)` | Constituents of the GL restriction | Supply this number h as `order` and select an `index` from 0 to h − 1. |
| z = gcd(n, q − 1) | Scalars in the SL center | Both PSL methods check the weighted dual exponent sum modulo z. |

The class splitting index is the gcd of q − 1 and all Jordan block sizes.
It can be computed before choosing the eigenvalue phases.

Supply one rational phase modulo one per primary in class order, and one
integer exponent per dual factor in row order. Phase zero denotes the
identity. For a degree-d orbit with phase a, Frobenius sends a to qa
modulo one. Its norm has phase (1 + q + ⋯ + qᵈ⁻¹)a. The sum of the norm
phases weighted by the primary multiplicities must be integral.

`RestrictionIndex` counts the determinant twists that preserve the dual
orbits and their full partitions. Adding a common integer multiple of
`DeterminantTwist` to the exponent vector leaves the restriction unchanged.
Exponent 1 gives value −1 on both classes. For exponent 2,
`IrreducibleValue` throws `NotSupportedException` even if the sum
in `Lift` vanishes.

These checks use a supplied prime power q from 2 through 2^53 − 1 and
verify the declared periods and disjointness on both sides. The returned
degree and terms retain symbolic q and the formal character arguments.

### Ordered SL constituents

When the restriction splits into h characters, select a row with
`OrderedConstituent`. This example gives the two conjugate values
of a split cuspidal restriction on a regular unipotent class of SL(2, 3).

```csharp
using System;
using Chevie;

var label = new GLJordanClass(2, new GLPrimary("x", 1, 2));
var sl = new SLCharacterExpression(label, [new("eta", 2, 1)], labelPower: 0);
var first = sl.OrderedConstituent(2, 0, [1, 0], originPower: 0);
var second = sl.OrderedConstituent(2, 1, [1, 0], originPower: 0);
Console.WriteLine(first.Degree);
Console.WriteLine(first.Components[1].Coefficient);
var a = first.Specialize(3, phases: [0], exponents: [2]);
var b = second.Specialize(3, phases: [0], exponents: [2]);
Console.WriteLine(a.Degree);
Console.WriteLine(a.Value);
Console.WriteLine(b.Value == a.Value.Conjugate());
Console.WriteLine(a.Value + b.Value);
// 1/2*q - 1/2
// 1/2
// 1
// E(3)
// True
// -1
```

The first two outputs are the symbolic degree and the weight of the
order-two component. At q = 3 the degree is one. The first value is a
primitive cube root of unity, the second is its conjugate, and their
sum recovers the GL value −1.

Supply the permutation as zero-based images of the dual slots in factor
order, then Frobenius order. At q = 3, adding 1/2 exchanges the dual
phases 2/8 and 6/8. `Specialize` checks this translation by 1/h and the full
restriction index, including when a Fourier coefficient vanishes.

Index zero is fixed by the Whittaker normalization. `WhittakerIntervals`
gives the degree-weighted column lengths of the dual partitions.
The class label is relative to a chosen representative. Supply
`originPower` as the determinant exponent of a Jordan basis of its
unipotent part. Concatenated standard upper Jordan chains give origin
zero. The expression stores the exponent modulo h. The Fourier exponent
is `labelPower + originPower − index`. Changing only `originPower` to one
exchanges the two values above.

`Components` lists the divisors d of h that divide every Jordan block
size. Each component retains its GL(n/d) expression, compressed dual
coordinates and polynomial weight. For d > 1, `Gauss` records the product
over the nontrivial characters of the order-d subgroup, raised to n/d.
The default additive character uses the absolute trace. Supply
`additiveCharacterSquareClass: -1` for a nonsquare scale in odd
characteristic. `Terms` retains zero weights and the component order.

The default `maximumTerms` of 100,000 bounds the combined expansion
and any remaining prime-field Gauss sum. Exact specialization uses
dense cyclotomic arithmetic, so large conductors can be expensive.
The symbolic expression is available before choosing q.

### Descent from SL to PSL

Call `IrreduciblePSLValue` on the same `SLCharacterExpression` to
evaluate a character on PSL(n, q) using a determinant-one representative.
The method checks the SL class and dual labels and requires an
irreducible restriction with trivial action of the SL center.

```csharp
using System;
using Chevie;

var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
var sl = new SLCharacterExpression(label, [new("eta", 2, 1)]);
var value = sl.IrreduciblePSLValue(5, phases: [new Rational(1, 6)], exponents: [2]);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Terms.Count);
Console.WriteLine(value.Terms[0].Coefficient);
// q - 1
// 2
// -1
```

The SL center has order z = gcd(n, q − 1). Multiplying a representative
by a central scalar c multiplies argument j by c raised to the size of
dual partition j. The value is independent of the representative when
the sum of the exponents weighted by those sizes is zero modulo z.

In PSL(2, 5), z = 2. The phases 1/6 and 2/3 differ by the central
scalar −1. Both give the same value 1 for exponent 2 in the symbolic
sum −η(b) − η(F(b)). Exponent 1 fails the center check. The GL center
has order 4 here, so exponent 2 would also fail the PGL descent check.
`IrreduciblePSLValue` rejects split restrictions even when the center
acts trivially. Use the ordered method below to select a constituent.

### Ordered PSL constituents

For a split restriction, select the SL constituent in Whittaker order
and call `SpecializePSL`. All constituents have the central character
of the original GL row. They descend together when the center check
above passes. The symbolic degree, Fourier terms and Gauss factors carry
over unchanged. Each value is taken once on a marked SL lift.

```csharp
using System;
using Chevie;

var label = new GLJordanClass(4, new GLPrimary("b", 2, 2));
var companion = new SLCharacterExpression(label, [new("eta", 2, 2)], labelPower: 0);
var standard = new SLCharacterExpression(label, [new("eta", 2, 2)], labelPower: 1);
for (var index = 0; index < 2; index++)
{
    var row = companion.OrderedConstituent(2, index, [1, 0], originPower: 1);
    var rebased = standard.OrderedConstituent(2, index, [1, 0], originPower: 0);
    var original = row.SpecializePSL(3, phases: [new Rational(1, 4)], exponents: [2]);
    var translated = rebased.SpecializePSL(3, phases: [new Rational(3, 4)], exponents: [2]);
    Console.WriteLine($"Index {index} gives {original.Value} on the first lift and {translated.Value} on the second.");
}
// Index 0 gives 0 on the first lift and 0 on the second.
// Index 1 gives 3 on the first lift and 3 on the second.
```

Multiplying the lift by −1 changes the phase to 3/4 and leaves the
unipotent part unchanged. Keep the same determinant mark and constituent
index. If you also change the origin, compensate in the relative class
label so its sum with the Jordan determinant exponent stays fixed
modulo the class splitting index. Use the supplied exponent before
reduction modulo h. Here switching from the companion
origin to standard chains requires `originPower: 0` and `labelPower: 1`.
Leaving the label at zero exchanges the two values. The caller supplies
both markings because the eigenvalue phases alone do not determine them.

## Rational Jordan classes for GU

`GUJordanClass` describes a class in the unitary isometry group GU(n, q)
on a Hermitian space over the field of order q². Write F(x) = x^q for
ordinary Frobenius and τ(x) = 1/F(x) for signed Frobenius. Supply a
`GUPrimary` for each distinct τ-orbit of nonzero eigenvalues. Its
`Degree` is the exact period d under τ. The partition lists the Jordan
block sizes at one eigenvalue in the orbit.

| Desired value | Entry point | Additional input |
| --- | --- | --- |
| All unipotent character values on the class | [`UnipotentValues.GUOnClass`](#unipotent-characters-on-a-supplied-gu-class) | None |
| One Deligne–Lusztig value | [`GUDeligneLusztigExpression`](#formal-delignelusztig-values-on-a-supplied-gu-class) | Weyl word and one character name per cycle |
| One ordinary GU character value | [`GUCharacterExpression`](#ordinary-irreducible-characters-on-a-supplied-gu-class) | Ordered dual orbits under multiplication by −q and their partitions |
| One ordinary PGU character value | [`PGUCharacterExpression`](#ordinary-pgu-characters-by-descent) | Dual row trivial on the center and the scalar stabilizer order of the GU lift |
| One irreducible restriction to SU | [`SUCharacterExpression`](#irreducible-restrictions-to-su) | Dual row, relative class label and supplied phases and exponents at q |
| One ordered SU constituent | [`SUCharacterExpression.OrderedConstituent`](#ordered-su-constituents) | SU labels, self-twist order and permutation, regular Whittaker index and Hermitian cut origin |
| One irreducible restriction on PSU | [`SUCharacterExpression.IrreduciblePSUValue`](#descent-from-su-to-psu) | SU labels for an irreducible restriction trivial on the SU center |
| One ordered PSU constituent | [`OrderedSUCharacterExpression.SpecializePSU`](#ordered-psu-constituents) | Ordered SU row trivial on the SU center and a marked determinant-one lift |

```csharp
using System;
using Chevie;

var label = new GUJordanClass(4, new GUPrimary("b", 2, 1), new GUPrimary("a", 1, 2));
Console.WriteLine(label.TypeName);
Console.WriteLine(label.CentralizerOrder.Evaluate(3));
Console.WriteLine(label.ClassSize.Evaluate(3));
Console.WriteLine(label.ClassMultiplicity.Evaluate(3));
Console.WriteLine(label.ClassMultiplicity.Evaluate(2));
// 1:[2] | 2:[1]
// 96
// 544320
// 8
// 0
```

The two eigenvalues in orbit `b` give a split factor q² − 1. The
size-two block at `a` contributes q(q + 1). At q = 3 there are eight
classes of this type, each with 544,320 elements. At q = 2 no orbit
of period two exists, so `ClassMultiplicity` vanishes.

| Period d | `FieldDegree` over F_q | `NormToDegree` | Centralizer factor for m equal blocks, with r = q^d |
| --- | --- | --- | --- |
| Odd | 2d | d, with norm one | GU(m, r) |
| Even | d | null | GL(m, r) |

`CentralizerOrder` includes the unipotent radical. `Primary` keeps the
input order while `TypeName` sorts the unnamed components. Construction
validates distinct identifiers, positive block sizes and the weighted
dimension. Field membership, norms and exact periods are assumptions on
the formal representatives. Each `OrbitConditions` tuple requires
`Left` to differ from `Right` after `Power` ordinary q-Frobenius steps
and inversion when `Inverted` is true. Together these inequalities exclude
shorter periods and intersections between orbits of equal length.

### Unipotent characters on a supplied GU class

`UnipotentValues.GUOnClass` computes all unipotent irreducible character
values on a supplied `GUJordanClass` of positive dimension. The resulting
`GUUnipotentColumn` keeps the class in `Class` and uses the row labels and
partitions of `UnipotentValues.GU(n)`.

```csharp
using System;
using Chevie;

var mixed = new GUJordanClass(7, new GUPrimary("b", 2, 1, 1), new GUPrimary("a", 1, 2, 1));
var column = UnipotentValues.GUOnClass(mixed);
Console.WriteLine(column.RowNames[8]);
Console.WriteLine(string.Join(",", column.RowPartitions[8]));
Console.WriteLine(column[8]);
Console.WriteLine(column[8].Evaluate(3));
// ^2A2:1.1
// 4,1,1,1
// -q^3 - q
// -30
```

Here the orbit of period two contributes a GL(2, q²) Green factor.
The period-one orbit contributes a GU(3, q) Green factor on the Jordan
partition [2, 1]. The torus character is trivial, so renaming or reordering
the orbits preserves the values. For a specific q, check that
`mixed.ClassMultiplicity.Evaluate(q)` is positive and that the supplied
representatives satisfy the field, norm and orbit conditions.

### Formal Deligne–Lusztig values on a supplied GU class

`GUDeligneLusztigExpression` evaluates R_T^GU(n)(θ) symbolically. Supply a
`GUJordanClass`, a Weyl word in zero-based adjacent transpositions and one
distinct character name per torus cycle. Names start with an ASCII letter
and continue with ASCII letters, digits or underscores. The empty word
reverses the natural weights. Cycles start at their least index and appear
in increasing order of that index.

```csharp
using System;
using Chevie;

var label = new GUJordanClass(5, new GUPrimary("x", 2, 1), new GUPrimary("y", 3, 1));
var f = new GUDeligneLusztigExpression(label, [1], ["eta", "psi"]);
Console.WriteLine(string.Join(", ", f.CharacterModuli));
Console.WriteLine(f.Terms.Count);
var atom = f.Terms[4].Atoms[1];
Console.WriteLine($"{atom.Character} on {atom.Orbit}, power {atom.FrobeniusPower}, inverted {atom.Inverted}");
Console.WriteLine(f.TrivialCharacterValue);
// q^2 - 1, q^3 + 1
// 6
// psi on y, power 1, inverted True
// 6
```

Here `TorusCycles` gives (0, 4) and (1, 2, 3). Their lengths L give
character parameter moduli q^L − (−1)^L. The two choices for x and three
for y yield six terms. Each term multiplies its polynomial `Coefficient`
by the ordered character evaluations in `Atoms`. In the fifth term the
second atom represents ψ(τ(y)) = ψ(y^(−q)). In general, `FrobeniusPower` counts
ordinary q-powers and `Inverted` records inversion for odd powers.

Setting all atoms to one gives `TrivialCharacterValue`. If the semisimple
part misses the torus, `Terms` is empty and this value is zero. The
`maximumTerms` limit (default 100,000) counts matching points including
all conjugates. Exceeding it throws `InvalidOperationException`.

### Ordinary irreducible characters on a supplied GU class

`GUCharacterExpression` evaluates one ordinary irreducible row on a
`GUJordanClass`. Each `GUCharacterFactor` gives a distinct formal character
name, its declared period d under multiplication by −q on dual exponents,
and a nonincreasing partition λ. The cyclic modulus is q^d − (−1)^d.
The factors must contribute a total dimension of n, counting d times the
size of each λ. These partitions label the dual centralizer characters
independently of the Jordan blocks on the class.

```csharp
using System;
using Chevie;

var label = new GUJordanClass(2, new GUPrimary("b", 2, 1));
var value = new GUCharacterExpression(label, [new GUCharacterFactor("eta", 2, 1)]);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Factors[0].Modulus);
foreach (var term in value.Terms)
{
    var p = term.Arguments[0][0];
    Console.WriteLine($"{value.Factors[0].Character} on {p.Orbit}, power {p.FrobeniusPower}, exponent {p.Exponent}");
}
// q + 1
// q^2 - 1
// eta on b, power 0, exponent 1
// eta on b, power 1, exponent -1
```

Both coefficients are one, giving the principal series value **η(b) + η(τ(b))**.
In general, multiply the `GUNormPower` entries in `Arguments[j]` and
apply the character in `Factors[j]` to that product. Each entry starts
with the named representative x. If `InverseConjugatePower` is positive,
start with 1/F^k(x) for that power k instead. Take the norm from
`FieldDegree` to `NormDegree`, apply F to the power `FrobeniusPower`,
then raise the result to the signed `Exponent`.

The signed periods and the disjointness of equal-period orbits listed by
`DistinctOrbitPairs` are assumptions on the formal parameters. For a
single period-one factor, setting its character to one gives the
corresponding row of `UnipotentValues.GUOnClass` by summing the
coefficients. An empty sum is zero. The default `maximumTerms` of
100,000 bounds both the torus choices and the matched points before
collection.

### Ordinary PGU characters by descent

`PGUCharacterExpression` uses a GU lift of a class in the full quotient
by the q + 1 norm-one scalars. The lifted character must be trivial on
that center. Its degree and ordered terms then descend unchanged.

```csharp
using System;
using Chevie;

var label = new GUJordanClass(2, new GUPrimary("b", 2, 1));
var value = new PGUCharacterExpression(label, [new GUCharacterFactor("eta", 1, 2)],
    scalarOrder: 2);
const int exponent = 2;
value.ValidateCharacterExponents(3, [exponent]);
value.ValidateLift(3, [new Rational(1, 8)]);
value.ValidateLift(3, [new Rational(3, 8)]);
Console.WriteLine(value.ScalarModulus);
Console.WriteLine(value.ScalarWeights[0] * exponent);
Console.WriteLine(value.Terms[0].Arguments[0].Count);
// q + 1
// 4
// 2
```

At q = 3 the weighted exponent 4 vanishes modulo q + 1. Exponent 1
would give a weighted exponent of 2 and fail descent. The two factors
in the argument give η(b/F(b)). The supplied phases differ by 1/4,
a norm-one scalar of order four. The quadratic determinant character
has value −1 on both lifts.

Construction checks the formal GU labels and requires `ScalarOrder` to
divide n. The following checks leave the expression symbolic.

- `ValidateCharacterExponents` assumes q is a prime power and requires
  q ≥ 2. Supply one exponent per dual factor in input order. It checks
  full, disjoint orbits under multiplication by −q.
  A common norm-one scalar c multiplies argument j by c raised to the size
  of dual partition j. The sum of the exponents weighted by these
  `ScalarWeights` must vanish modulo q + 1.
- `ValidateLift` verifies that q is a prime power from 2 through 2^53 − 1.
  Supply one rational phase modulo one per primary orbit in input order.
  It checks signed periods, disjointness and the
  exact order of the norm-one scalars preserving the spectrum with its
  Jordan partitions. This order contributes no multiplier to the value.

### Irreducible restrictions to SU

Use `SUCharacterExpression` for a GU row that stays irreducible on
SU(n, q). Supply a GU class and a dual row, then check the class and
character labels at a prime power q. The resulting degree and terms
remain symbolic.

```csharp
using System;
using Chevie;

var label = new GUJordanClass(2, new GUPrimary("x", 1, 2));
var su = new SUCharacterExpression(label, [new("eta", 2, 1)], labelPower: 1);
Console.WriteLine(su.DeterminantTwist[0].Evaluate(5));
Console.WriteLine(su.ClassSplittingIndex(5));
Console.WriteLine(su.RestrictionIndex(5, [1]));
Console.WriteLine(su.RestrictionIndex(5, [2]));
var value = su.IrreducibleValue(5, phases: [0], exponents: [1]);
Console.WriteLine(value.Degree);
Console.WriteLine(value.Terms[0].Coefficient);
// -4
// 2
// 1
// 2
// q + 1
// 1
```

At q = 5 a determinant twist shifts the period-two exponent by −4
modulo 24. This regular unipotent GU class contains two SU classes.
`labelPower` selects the second class relative to the chosen origin.
The GU row with exponent 1 restricts irreducibly. Exponent 2 gives two
constituents, so `IrreducibleValue` throws `NotSupportedException`.
For a split restriction, `Lift` gives the sum of all constituents.

- `ClassSplittingIndex` is the gcd of q + 1 and all Jordan block sizes.
  The relative label runs from zero to this index minus one. Supply one
  rational phase modulo one per primary orbit. The signed conjugates of
  a phase a are (−q)^j a for j from zero through the period minus one.
  Their sum across all orbits, weighted by the primary multiplicities,
  must be integral for the determinant to be one.
- `RestrictionIndex` counts the determinant twists preserving the dual
  orbits and their partitions. Supply one exponent per dual factor.
  Adding an integer multiple of `DeterminantTwist` preserves the
  restriction. Its entry for period d is (−1)^(d−1)(q^d − (−1)^d)/(q + 1),
  giving 1 − q for period two.

### Ordered SU constituents

Use `OrderedConstituent` to select one row of a split GU restriction.
This example evaluates both rows on a regular unipotent class of
SU(2, 9) and changes the origin of the class label.

```csharp
using System;
using Chevie;

var label = new GUJordanClass(2, new GUPrimary("x", 1, 2));
var su = new SUCharacterExpression(label, [new("eta", 2, 1)], labelPower: 0);
OrderedSUCharacterExpression Row(int index, int origin) =>
    su.OrderedConstituent(2, index, [1, 0], originPower: origin);
Console.WriteLine(Row(0, 0).Degree);
Console.WriteLine(Row(0, 0).Components[1].Coefficient);
foreach (var origin in new[] { 0, 1 })
{
    var a = Row(0, origin).Specialize(9, phases: [0], exponents: [4]);
    var b = Row(1, origin).Specialize(9, phases: [0], exponents: [4]);
    Console.WriteLine($"{a.Value}, {b.Value}");
}
// 1/2*q + 1/2
// -1/2
// -1, 2
// 2, -1
```

The self-twist order h is two. The signed dual phases are −4/80
and 36/80 modulo one. Translation by 1/2 exchanges them. Supply the
permutation as zero-based images of the dual slots, in factor order
and then in signed Frobenius order. `Specialize` checks the full
stabilizer and the translation by 1/h against the supplied exponents.

The row and column have independent labels. Both moduli are two in
this example.

| Label | Modulus | Meaning |
| --- | --- | --- |
| Row `index` j | h = `RestrictionIndex(q, exponents)` | Eigenspace for exp(2πij/h) in the regular Whittaker normalization |
| Column `labelPower` | r = `ClassSplittingIndex(q)` | Relative determinant exponent from the chosen Hermitian cut origin |

At the canonical origin, cutting the unipotent chains into length-r
segments gives the same SU class as cutting the fixed regular frame. For another origin,
supply the determinant exponent of the Hermitian isometry between
these cuts. See [the cut construction and regular datum](https://github.com/darkl/TsChevie/blob/b571793bf14802032bca49727c4fa7492c8331e7/docs/unitary-clifford-traces.md).
The phases alone do not determine this mark. The Fourier weight uses
`labelPower + originPower − index`. To keep the same column when changing
origins, compensate in the relative label modulo r, using the origin
exponent before its reduction modulo h.

Each divisor d of h that divides every Jordan block size gives an
entry in `Components` with an ordinary GU(n/d) expression. For a period-e
dual factor with exponent k, the signed phase is
β = (−1)^(e−1) k / (q^e − (−1)^e). Compression takes the product
within each translation orbit, giving dβ + (d−1)/2 modulo one.
The resulting signed Frobenius orbits supply the smaller dual row.

`Terms` retains the polynomial coefficients, signed norm arguments
and formal regular scalars in component order. The scalar records
the determinant character at −1 and any middle quadratic Gauss sum.
The default additive character uses the absolute trace. Pass
`additiveCharacterSquareClass: -1` for a nonsquare scale in odd
characteristic. The Gauss sum in the example is 3. The default
`maximumTerms` of 100,000 bounds the combined expansion and any
remaining prime-field Gauss sum.

### Descent from SU to PSU

`SUCharacterExpression.IrreduciblePSUValue` evaluates an irreducible GU
restriction on PSU(n, q) = SU(n, q)/Z(SU(n, q)). Supply a determinant-one
lift with the same inputs as for SU. The method checks the labels at q
and returns the symbolic degree and ordered terms. For a split restriction,
select an [ordered PSU constituent](#ordered-psu-constituents).

```csharp
using System;
using Chevie;

var label = new GUJordanClass(3, new GUPrimary("x", 1, 1), new GUPrimary("y", 2, 1));
var su = new SUCharacterExpression(label, [new("a", 1, 1), new("b", 2, 1)]);
var first = su.IrreduciblePSUValue(5, [new(1, 6), new(1, 24)], [2, 1]);
var second = su.IrreduciblePSUValue(5, [new(1, 2), new(3, 8)], [2, 1]);
Console.WriteLine(first.Degree);
Console.WriteLine(first.Terms.Count);
Console.WriteLine(second.Terms.Count);
// q^3 + 1
// 2
// 2
```

The SU center has order z = gcd(n, q + 1). Adding 1/z to each phase
multiplies the lift by a central scalar and preserves the relative class
label. Each dual exponent contributes its value times the size of its
partition. The sum must vanish modulo z for the scalar factors to cancel
in every term. This check also applies to an empty sum.

Here z = 3. The two lifts differ by a phase of 1/3 and the weighted
exponent is 2 + 1 = 3. Both give the value E(8) + E(8)³, where E(8)
is exp(2πi/8). The row fails the stronger PGU condition modulo 6.
Exponents `[1, 1]` give an irreducible SU restriction but fail PSU
descent with `ArgumentException`.

### Ordered PSU constituents

Select a split SU row with `OrderedConstituent` and call `SpecializePSU`
on a marked SU lift. All constituents inherit the central character of
the original GU row. The same condition modulo gcd(n, q + 1) applies
before compression, even if the value is zero.

In PSU(4, 3) the two dual factors below have partition size two.
The weighted exponent is 2·0 + 2·2 = 4, so both constituents descend.

```csharp
using System;
using Chevie;

var label = new GUJordanClass(4, new GUPrimary("x", 1, 2), new GUPrimary("y", 1, 2));
GUCharacterFactor[] factors = [new("a", 1, 2), new("b", 1, 2)];
var first = new SUCharacterExpression(label, factors, labelPower: 0);
var rebased = new SUCharacterExpression(label, factors, labelPower: 1);
for (var index = 0; index < 2; index++)
{
    var a = first.OrderedConstituent(2, index, [1, 0], originPower: 0);
    var moved = first.OrderedConstituent(2, index, [1, 0], originPower: 1);
    var b = rebased.OrderedConstituent(2, index, [1, 0], originPower: 1);
    var original = a.SpecializePSU(3, phases: [0, new(1, 2)], exponents: [0, 2]);
    var otherColumn = moved.SpecializePSU(3, phases: [0, new(1, 2)], exponents: [0, 2]);
    var translated = b.SpecializePSU(3, phases: [new(1, 2), 0], exponents: [0, 2]);
    Console.WriteLine($"Row {index} gives {original.Value}, {otherColumn.Value}, {translated.Value}.");
}
// Row 0 gives 3, 0, 3.
// Row 1 gives 0, 3, 0.
```

Each line keeps the Whittaker index fixed. The middle value changes
only the origin, which selects the other column. The last value restores
the original column by changing the relative label as well. It also
multiplies the lift by −1, exchanging the primary eigenvalues while
preserving the unipotent part. At a fixed origin this scalar translation
alone leaves the relative label unchanged.

To preserve the column across origins, keep `labelPower + originPower`
fixed modulo the class splitting index, here two. Use the supplied
origin exponent before reducing it modulo the self-twist order.

## Rational Jordan classes for Sp

For Sp(2n, q) with n ≥ 1 and q odd, supply a profile to `SpJordanClass`.
The same profile supplies the class invariants and each character calculation.

| Calculation | Entry point | Row or coordinate order |
| --- | --- | --- |
| [All unipotent rows](#unipotent-characters-on-a-supplied-sp-class) | `UnipotentValues.SpOnClass` | `UnipotentValues.Sp(2 * n)` |
| [Formal torus induction](#formal-delignelusztig-values-for-sp) | `SpDeligneLusztigExpression` | Signed cycles by least weight index |
| [Regular toral irreducible](#regular-toral-characters-of-sp) | `SpRegularCharacterExpression` | Same cycle order |
| [GL and GU dual factors](#sp-characters-with-gl-and-gu-dual-factors) | `SpLeviCharacterExpression` | Named factors in supplied order |
| [Any residual row at dual +1](#nonuniform-residual-sp-characters) | `SpResidualCharacter` | Full unipotent catalog of the residual rank |
| [Uniform rows only](#uniform-residual-sp-characters) | `SpUniformResidual` | Same indices, restricted to singleton Fourier families |
| [Ordered orthogonal factors at dual −1](#ordered-orthogonal-factors-for-sp) | `SpOrthogonalCharacterExpression` | Ordered beta sets and any row at dual +1 |

On the class side both eigenvalues +1 and −1 can occur, each with its own
rational unipotent label.

Away from ±1, one `SpPrimary` describes a Frobenius orbit of traces
y = x + x⁻¹. The degree d belongs to y. Sign +1 means that the two
roots of X² − yX + 1 lie in the trace field. Sign −1 means they form a
norm-one conjugate pair over its quadratic extension. Their centralizer
factor uses GL for sign +1 and GU for sign −1 over qᵈ, regardless of the
parity of d. A partition of size m occupies rank dm.

For each eigenvalue ±1 present, use a single `SpSelfDualBlock` with the rank of
that space and an exact column name from `GreenTable.Sp(2 * rank)`.
The suffix in `2(2)` selects one of two rational forms of partition (2).
The two roots have independent labels. `SimilitudePartner` records the
action of a nonsquare similitude without identifying the two forms in Sp.

```csharp
using System;
using Chevie;

var label = new SpJordanClass(6,
    [new(1, -1, 1), new(1, 1, 1)], new SpSelfDualBlock(1, 1, "2(2)"));
Console.WriteLine($"{label.Primary[0].Orbit} has sign {label.Primary[0].Block.Sign}.");
Console.WriteLine($"{label.ClassMultiplicity.Evaluate(5)} classes of size {label.ClassSize.Evaluate(5)}.");
Console.WriteLine($"Centralizer order {label.CentralizerOrder.Evaluate(5)}.");
// x1 has sign 1.
// 2 classes of size 1904175000000.
// Centralizer order 240.
```

`TypeName` uses the canonical TsChevie profile order. The formal names
x1, x2, … follow that order. Each occurrence needs a distinct trace orbit
of exact degree d, excluding y = ±2. `OrbitCapacities` compares required
counts with the available orbits of each degree and sign. Check
`ClassMultiplicity` before using the class size at a given q. For example,
the profile above is absent at q = 3 because no split trace of degree one
is available. These inputs specify formal classes without choosing field
elements.

### Unipotent characters on a supplied Sp class

For odd q, `UnipotentValues.SpOnClass` returns every unipotent irreducible
value on the supplied profile, including semisimple and mixed classes.
The row order matches `UnipotentValues.Sp(label.Dimension)`. Rank one
uses the partitions 11 and 2. Higher ranks use symbols.

The two rational labels matter independently. For example, keep the
+1 label fixed and vary the −1 label on Sp(4).

```csharp
using System;
using Chevie;

foreach (var minus in new[] { "2(11)", "2(2)" })
{
    var label = new SpJordanClass(4, [], new(1, 1, "2(11)"), new(-1, 1, minus));
    var column = UnipotentValues.SpOnClass(label);
    Console.WriteLine($"{column.RowNames[5]} on {minus} gives {column[5]}.");
}
// (0,1,2|) on 2(11) gives 1/2*q - 1/2.
// (0,1,2|) on 2(2) gives -1/2*q - 1/2.
```

The two classes have identical trivial-character Deligne–Lusztig
values on every torus. The defect-three almost character contributes
with opposite signs, separating the two cuspidal values by q. The
indexer returns a `LaurentPolynomial` with rational coefficients.
Check class availability before evaluating at a specific odd prime power.

### Formal Deligne–Lusztig values for Sp

For odd q, pass an `SpJordanClass`, a type C Weyl word and one distinct
character name per signed torus cycle to `SpDeligneLusztigExpression`.
Generator 0 inverts the first weight. Generator i > 0 swaps weights
i − 1 and i. The cycles start at their least zero-based indices and
appear in increasing order of those indices. In each term, atom i uses
`Characters[i]` on `TorusCycles[i]`. The return sign ε gives the
character modulus qᴸ − ε for a cycle of length L.

| Convention | [GU](#formal-delignelusztig-values-on-a-supplied-gu-class) | Sp |
| --- | --- | --- |
| Empty Weyl word | Reversed weights | Positive one-cycles |
| Order of candidate factors | Supplied orbit order | Canonical trace order, then +1 and −1 if present |
| Return sign ε | (−1)^L | Product of the signs around the cycle |
| Inversion at Frobenius power k | Exactly when k is odd | Both choices for each trace orbit, one choice for a constant root |

```csharp
using System;
using Chevie;

var label = new SpJordanClass(8, [new(2, -1, 1)], new SpSelfDualBlock(-1, 2, "22(11)"));
var f = new SpDeligneLusztigExpression(label, [0, 1], ["eta", "psi", "tau"]);
Console.WriteLine(string.Join(", ", f.CharacterModuli));
Console.WriteLine($"{f.Terms.Count} terms with first coefficient {f.Terms[0].Coefficient}.");
var atom = f.Terms[3].Atoms[0];
Console.WriteLine($"{atom.Character} uses {atom.Orbit}, power {atom.FrobeniusPower}, inverted {atom.Inverted}.");
Console.WriteLine(f.TrivialCharacterValue);
// q^2 + 1, q - 1, q - 1
// 4 terms with first coefficient 3*q + 1.
// eta uses x1, power 1, inverted True.
// 12*q + 4
```

The negative two-cycle takes x1, its inverse, its Frobenius conjugate
and the inverse of that conjugate, in order. Each term also contains
ψ(−1) and τ(−1) for the two positive one-cycles. The rational class
`22(11)` supplies the coefficient 3q + 1. Changing it to `22(2)` gives
q + 1. Setting every atom to one gives `TrivialCharacterValue`.

In general, a trace orbit of degree d and sign s can receive a cycle
when d divides L and ε = s^(L/d). It consumes L/d units of multiplicity.
For example, a nonsplit trace of degree two can receive a negative
two-cycle or, given multiplicity two, a positive four-cycle. Its Green
factor uses GU over q² in both cases.

An empty `Terms` list means the torus misses the class.

### Sp marks and expansion limits

The ordinary character constructors produce symbolic expressions.
Use `ValidateParameters` to check a choice of marks at an odd prime
power q up to 2⁵³ − 1. The coefficients stay symbolic. Call
[`Specialize`](#exact-sp-character-values) with the same arguments
to compute the exact degree and value.

| Input | Order | Entries |
| --- | --- | --- |
| Class phases | `label.Primary` in canonical order | One rational phase modulo one per xᵢ |
| Regular exponents | `row.DeligneLusztig.Characters` | One integer per signed cycle |
| Levi and involution series exponents | `row.Factors` in supplied order | One integer per named factor, shared by all parts of its partition |

The class labels and dual symbols at ±1 take no marks.
For degree d and sign ε the dual exponent k gives phase k/(qᵈ − ε).
Each phase must have 2d distinct images under Frobenius and inversion
with the declared signed return. Orbits must be disjoint within each
list. The class and character lists are checked independently.

**`maximumTerms` defaults to 100,000.** The torus and regular constructors
count matched points, including reciprocal choices. The Levi constructor
applies the limit separately to the product of cycle choices across
all factors (including the residual row), the matched points for each
choice and the distinct determinant tuples before cancellation.
The involution series also bounds the Fourier family, ordered symbol
expansion and combined cycle choices. It counts nonzero matches per
choice and includes fixed quadratic powers in the tuple key.
Exceeding any bound throws `InvalidOperationException` even if the
final expression would be shorter. Supply a positive `maximumTerms`
to change the bound.

### Regular toral characters of Sp

For odd q, `SpRegularCharacterExpression` gives the ordinary irreducible
associated with a torus character in general position. It takes the same
profile, word and character names as `SpDeligneLusztigExpression`.
With s positive cycles in rank n, the sign (−1)^(n − s) makes the degree
positive. The original induction remains available as `DeligneLusztig`.
The signed `Terms` follow the ordinary character order on argument tuples.

```csharp
using System;
using Chevie;

var label = new SpJordanClass(6,
    [new(1, -1, 1), new(1, 1, 1)], new SpSelfDualBlock(1, 1, "2(2)"));
var row = new SpRegularCharacterExpression(label, [0], ["eta", "psi", "tau"]);
row.ValidateParameters(7, phases: [new(1, 6), new(1, 8)], exponents: [1, 1, 2]);
Console.WriteLine($"Sign {row.Sign}, degree {row.Degree.Evaluate(7)} at q = 7.");
Console.WriteLine($"{row.Terms.Count} terms, first coefficient {row.Terms[0].Coefficient}.");
// Sign -1, degree 47059200 at q = 7.
// 8 terms, first coefficient -1.
```

Here x1 is split and x2 is nonsplit. The character moduli in cycle
order are q + 1, q − 1 and q − 1. At q = 7, replacing the last exponent
by 5 makes τ the inverse of ψ and fails validation.

### Sp characters with GL and GU dual factors

For `SpLeviCharacterExpression`, supply one `SpCharacterFactor` per
distinct reciprocal orbit away from ±1. Its degree d, sign ε and
partition of m specify a GL(m, qᵈ) row for ε = +1 or a GU(m, qᵈ) row
for ε = −1. Each factor occupies rank dm. These ranks sum to n − r,
where r is the optional residual rank at dual +1. With r = 0 and
multiplicity one throughout, this gives the regular toral case.

This Sp(8) example combines the GU partition (2) and GL partition (1,1).
The class has a size-two Jordan block at each of two trace orbits.

```csharp
using System;
using Chevie;

var label = new SpJordanClass(8, [new(1, -1, 2), new(1, 1, 2)]);
var row = new SpLeviCharacterExpression(label,
    [new("zeta", 1, -1, 2), new("alpha", 1, 1, 1, 1)]);
row.ValidateParameters(5, phases: [new(1, 4), new(1, 6)], exponents: [2, 1]);
Console.WriteLine($"Levi sign {row.Sign}, degree {row.Degree.Evaluate(5)} at q = 5.");
var norm = row.Terms[1].Arguments[1][0];
Console.WriteLine($"{row.Terms.Count} terms. The second uses the norm of {norm.Orbit} from degree {norm.NormFromDegree} to {norm.NormToDegree}.");
// Levi sign -1, degree 33058509120 at q = 5.
// 17 terms. The second uses the norm of x1 from degree 2 to 1.
```

Here the class phases put the split orbit first. The dual exponents
put the unitary factor first. At q = 5, exponent 2 gives a full orbit
modulo 6 for `zeta`. Swapping the exponents puts 2 modulo 4 on `alpha`,
where it is self-inverse and fails validation.

Argument i is a product of powers for factor i. Split cycles retain
formal norms. Unitary cycles give alternating Frobenius powers, with
equal powers combined.

### Uniform residual Sp characters

For a positive-rank factor at +1 on the dual side, use
`SpUniformResidual` to require a uniform row. Choose rank r and
a zero-based index in the full `UnipotentValues.Sp(2 * r)` row order.
At rank one, index 0 selects
Steinberg (`11`) and index 1 selects the trivial character (`2`).
Only singleton Fourier families are uniform. This selector throws
`NotSupportedException` for other rows.

This Sp(4) example pairs the rank-one Steinberg row with a GU(1) factor.

```csharp
using System;
using Chevie;

var label = new SpJordanClass(4, [new(1, -1, 1)], new SpSelfDualBlock(1, 1, "11"));
var residual = new SpUniformResidual(rank: 1, characterIndex: 0);
var row = new SpLeviCharacterExpression(label, residual, [new("eta", 1, -1, 1)]);
row.ValidateParameters(5, phases: [new(1, 6)], exponents: [1]);
Console.WriteLine($"Row {residual.RowName}, sign {row.Sign}, degree {row.Degree}.");
Console.WriteLine($"{row.Terms.Count} terms, first coefficient {row.Terms[0].Coefficient}.");
// Row 11, sign -1, degree q^4 - q^3 + q^2 - q.
// 3 terms, first coefficient -q + 1.
```

The residual split rank cancels in the Levi sign.
When r = n, pass an empty factor list. The result then has no determinant
arguments and agrees with the selected row of `UnipotentValues.SpOnClass`.

### Nonuniform residual Sp characters

`SpResidualCharacter` accepts every unipotent row at dual +1 in the
same catalog order. Read `row.ResidualCharacter` for either selector.
The `row.Residual` property returns the supplied `SpUniformResidual`
selector or null.

For the rank-two cuspidal row below, the uniform part gives −1/2 at
each of two determinant arguments. The paired local traces at the
class eigenvalues +1 and −1 add q/2 or −q/2 according to the rational
label at −1. The dual parameter stays fixed.

```csharp
using System;
using Chevie;

var residual = new SpResidualCharacter(rank: 2, characterIndex: 5);
foreach (var minus in new[] { "2(11)", "2(2)" })
{
    var label = new SpJordanClass(6, [new(1, 1, 1)], new(1, 1, "2(11)"), new(-1, 1, minus));
    var row = new SpLeviCharacterExpression(label, residual, [new("eta", 1, 1, 1)]);
    row.ValidateParameters(5, phases: [new(1, 4)], exponents: [1]);
    Console.WriteLine($"{minus} gives twice the first coefficient {2 * row.Terms[0].Coefficient}.");
}
// 2(11) gives twice the first coefficient q - 1.
// 2(2) gives twice the first coefficient -q - 1.
```

The expansion includes every odd defect allowed by the residual rank
and the two class spaces. If either class eigenvalue +1 or −1 is absent,
only defect one contributes.

### Ordered orthogonal factors for Sp

Use `SpOrthogonalCharacterExpression` when the dual −1 space has dimension
2j with j ≥ 1. Supply its two strictly increasing, nonnegative beta sets
to `SpOrthogonalSymbol` in the desired order. The difference of
their lengths must be even. It gives the split form for a multiple of
four and the nonsplit form otherwise. Transposing distinct rows selects
the diagonal conjugate, even when the lengths agree. Equal rows give
one label.

All ordered orthogonal rows are supported. If s entries occur in just
one row, the Fourier expansion has 2ˢ columns, subject to the
[expansion limits](#sp-marks-and-expansion-limits). The uniform selector
`SpUniformOrthogonalSymbol` and its `SpInvolutionSeriesExpression`
constructor restrict s to zero or two.

At dual +1, omit the row for rank zero or supply a `SpResidualCharacter`
of rank r in the full unipotent catalog order. Both factors can be
nonuniform. The positive family identifies transposed symbols, giving
2^(s − 1) columns for s single entries on that side. The GL and GU
factors fill rank n − j − r. Read the supplied positive row through
`PositiveCharacter`. The `Positive` property returns the uniform selector
only when the caller supplied a `SpUniformResidual`.

With j = 0 use `SpLeviCharacterExpression`. Together these entry points
cover the ordinary parameter families for split Sp in odd characteristic
on supplied Jordan profiles. Specialization uses marks for the
supplied class and character. Class enumeration and projective
descent are outside these entry points.

Each term multiplies the free determinant characters in `Arguments`
by the fixed `QuadraticPowers` and the coefficient A(q) + G B(q).
For a primary of degree d and sign ε the fixed power is xᵢ^((qᵈ − ε)/2).
The branches give G = √q for q ≡ 1 and G = i√q for q ≡ 3 modulo four.
To get the full central sign, multiply `CoreCentralSign` by (−1) raised
to the sum of the free exponents weighted by their partition sizes.

```csharp
using System;
using Chevie;

var label = new SpJordanClass(4, [new(1, 1, 1)], new SpSelfDualBlock(1, 1, "2(11)"));
var row = new SpInvolutionSeriesExpression(label, new SpUniformOrthogonalSymbol([2], [0]), []);
row.ValidateParameters(5, phases: [new(1, 4)], exponents: []);
Console.WriteLine($"Witt sign {row.Negative.WittSign}, twice the degree {2 * row.Degree}.");
foreach (var branch in row.Branches)
{
    var term = branch.Terms[0];
    Console.WriteLine($"q = {branch.QMod4} mod 4 gives twice A = {2 * term.RationalPart}, twice B = {2 * term.GaussCoefficient}.");
}
// Witt sign 1, twice the degree q^2 + 1.
// q = 1 mod 4 gives twice A = 1, twice B = 1.
// q = 3 mod 4 gives twice A = 1, twice B = -1.
```

Here the single term has the fixed power x₁^((q − 1)/2). Reversing
the rows changes the sign of B. Changing the rational class label
from `2(11)` to `2(2)` at the same time restores the original value.

#### A nonuniform orthogonal row in Sp(8)

This nonsplit symbol has four single entries. The class spaces at +1
and −1 have ranks three and one, so a column of signed half-defect −2
contributes to the rational part. Its contribution changes sign with
the residue of q.

```csharp
using System;
using Chevie;

var label = new SpJordanClass(8, [], new(1, 3, "42(11,11)"), new(-1, 1, "2(2)"));
var symbol = new SpOrthogonalSymbol([0, 1, 2], [3]);
var row = new SpOrthogonalCharacterExpression(label, symbol, []);
foreach (var branch in row.Branches)
{
    var term = branch.Terms[0];
    Console.WriteLine($"q = {branch.QMod4} mod 4 gives 4A = {4 * term.RationalPart}, 2B = {2 * term.GaussCoefficient}.");
}
// q = 1 mod 4 gives 4A = q^3 + q, 2B = -q.
// q = 3 mod 4 gives 4A = -q^3 - q, 2B = -q.
```

#### Combining two nonuniform rows in Sp(14)

The rank-two row at dual +1 and the ordered rank-four symbol at dual
−1 leave rank one for the free character `eta`. On this class the
first term multiplies `eta(x1)`. Its q⁷ contribution requires both
higher-defect columns.

```csharp
using System;
using Chevie;

var label = new SpJordanClass(14, [new(1, 1, 1)], new SpSelfDualBlock(1, 6, "642(11,11,11)"));
var positive = new SpResidualCharacter(rank: 2, characterIndex: 5);
var negative = new SpOrthogonalSymbol([0, 1, 2], [3]);
var row = new SpOrthogonalCharacterExpression(label, negative, [new("eta", 1, 1, 1)], positive);
row.ValidateParameters(5, phases: [new(1, 4)], exponents: [1]);
foreach (var branch in row.Branches)
{
    var term = branch.Terms[0];
    Console.WriteLine($"q = {branch.QMod4} mod 4 gives 8A = {8 * term.RationalPart}, 8B = {8 * term.GaussCoefficient}.");
}
// q = 1 mod 4 gives 8A = q^7 - q^4, 8B = q^5 - q^4.
// q = 3 mod 4 gives 8A = -q^7 - q^4, 8B = q^5 + q^4.
```

### Exact Sp character values

`Specialize(fieldSize, phases, exponents)` checks both lists in
[mark order](#sp-marks-and-expansion-limits), even for an empty sum.
It leaves the symbolic row unchanged. The degree is a `BigInteger`.
Regular and Levi rows return a `Cyclotomic` value and a list of
contributions in symbolic order. A term multiplies its signed
`Coefficient` by its character factor `Theta`.

Ordered rows select the branch for q modulo four. Their
`CyclotomicRadicalValue` is `Constant` plus `RadicalCoefficient`
times the positive square root of `Radicand`. For q = pᶠ the square
factor p^floor(f/2) enters the coefficient. At q ≡ 3 modulo four
the coefficient includes i. A square field size or a vanishing
radical term gives radicand one and the entire value in `Constant`.

```csharp
using System;
using Chevie;

var split = new SpJordanClass(2, [new(1, 1, 1)]);
var regular = new SpRegularCharacterExpression(split, [], ["eta"]);
var result = regular.Specialize(7, phases: [new(1, 6)], exponents: [1]);
Console.WriteLine($"Degree {result.Degree}, value {result.Value} from {result.Terms.Count} terms.");

var label = new SpJordanClass(2, [], new SpSelfDualBlock(1, 1, "2(11)"));
var ordered = new SpOrthogonalCharacterExpression(label, new([1], [0]), []);
Console.WriteLine($"At q = 9 the value is {ordered.Specialize(9, [], []).Value}.");
Console.WriteLine($"At q = 27 the value is {ordered.Specialize(27, [], []).Value}.");
// Degree 8, value 1 from 2 terms.
// At q = 9 the value is 2.
// At q = 27 the value is (1/2) + (-3/2*E(4))*sqrt(3).
```

The evaluator combines each term's phases modulo one before constructing
a root of unity. Cyclotomic arithmetic uses dense polynomials. Large
conductors can be expensive, and a reduced order or common conductor
above `Int32.MaxValue` raises `OverflowException`.

## Tables on unipotent classes

Each factory takes a **dimension** and builds a full table. For the adjoint
PSp datum use the dimension of the covering symplectic space. Indices
start at zero. The algorithms work at every rank in the stated domains
and include the one-dimensional GL and GU tori. The last column below gives
the range of the checked-in coefficient comparisons. Larger tables are
computed by the same algorithms and can require substantially more time
and memory.

| Factories | Groups and dimensions | Entry variable | Complete reference tables |
| --- | --- | --- | --- |
| `GreenTable.GL(n)`, `GreenTable.GU(n)` | GL and GU, n ≥ 1 | q | n = 1–10 |
| `UnipotentValues.GL(n)`, `UnipotentValues.GU(n)` | GL and GU, n ≥ 1 | q | n = 1–10 |
| `GreenTable.SO(2 * n + 1)`, `UnipotentValues.SO(2 * n + 1)` | [Split SO(2n + 1, q)](#odd-dimensional-so-in-odd-characteristic), n ≥ 1 and q odd | q | ranks 1–6, dimensions 3–13 |
| `GreenTable.Spin(2 * n + 1)` | [Split Spin(2n + 1, q)](#odd-dimensional-spin-in-odd-characteristic), n ≥ 1 and q odd | v = √q | ranks 1–7, dimensions 3–15 |
| `UnipotentValues.Spin(2 * n + 1)` | [Split Spin(2n + 1, q)](#odd-dimensional-spin-in-odd-characteristic), n ≥ 1 and q odd | q | ranks 1–7, dimensions 3–15 |
| `GreenTable.SOCharacteristicTwo(2 * n + 1)`, `UnipotentValues.SOCharacteristicTwo(2 * n + 1)` | [Split SO(2n + 1, q)](#odd-dimensional-so-in-characteristic-two), n ≥ 1 and q even | q | ranks 1–6, dimensions 3–13 |
| `GreenTable.SOPlus(2 * n)`, `UnipotentValues.SOPlus(2 * n)` | [Split SO⁺(2n, q)](#split-even-dimensional-so-in-odd-characteristic), n ≥ 2 and q odd | q | ranks 2–6, dimensions 4–12 |
| `GreenTable.SOPlusCharacteristicTwo(2 * n)`, `UnipotentValues.SOPlusCharacteristicTwo(2 * n)` | [Split SO⁺(2n, q)](#split-even-dimensional-so-in-characteristic-two), n ≥ 2 and q even | q | ranks 2–6, dimensions 4–12 |
| `GreenTable.SOMinus(2 * n)`, `UnipotentValues.SOMinus(2 * n)` | [Nonsplit SO⁻(2n, q)](#nonsplit-even-dimensional-so-in-odd-characteristic), n ≥ 2 and q odd | q | ranks 2–6, dimensions 4–12 |
| `GreenTable.Sp(2 * n)` | Split Sp(2n, q), n ≥ 1 and q odd | v = √q | ranks 1–6, dimensions 2–12 |
| `UnipotentValues.Sp(2 * n)` | Split Sp(2n, q), n ≥ 1 and q odd | q | ranks 1–6, dimensions 2–12 |
| `GreenTable.GSp(2 * n)`, `UnipotentValues.GSp(2 * n)` | Split GSp(2n, q), n ≥ 1 and q odd | q | ranks 1–6, dimensions 2–12 |
| `GreenTable.PSp(2 * n)`, `UnipotentValues.PSp(2 * n)` | Split PGSp(2n, q), n ≥ 1 and q odd | q | ranks 1–6, dimensions 2–12 |
| `GreenTable.SpCharacteristicTwo(2 * n)`, `UnipotentValues.SpCharacteristicTwo(2 * n)` | Split Sp(2n, q), n ≥ 1 and q even | q | ranks 1–6, dimensions 2–12 |
| `GreenTable.GSpCharacteristicTwo(2 * n)`, `UnipotentValues.GSpCharacteristicTwo(2 * n)` | Split GSp(2n, q), n ≥ 1 and q even | q | ranks 1–6, dimensions 2–12 |
| `GreenTable.PSpCharacteristicTwo(2 * n)`, `UnipotentValues.PSpCharacteristicTwo(2 * n)` | Split PGSp(2n, q), n ≥ 1 and q even | q | ranks 1–6, dimensions 2–12 |

The `PSp` factories use the full rational adjoint group **PGSp**. For odd q,
[the image of Sp](#adjoint-psp-in-odd-characteristic) has index two and can
have more unipotent classes.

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

## Orthogonal tables

Where both tables are available for the same form, dimension and
characteristic, they share
`ColumnNames`, `ColumnPartitions`, `Classes` and `ClassSizes` in the same
order. Look up a column once and use its index in both tables. Select
rows separately because the two bases can have different sizes.

### Odd-dimensional SO in odd characteristic

Pass the dimension 2n + 1 to `GreenTable.SO` and `UnipotentValues.SO`.

```csharp
using System;
using System.Linq;
using Chevie;

var green = GreenTable.SO(5);
var characters = UnipotentValues.SO(5);
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
var row = green.RowNames.ToList().IndexOf("B2:1,1|");
foreach (var name in new[] { "311(11)", "311(2)" })
{
    var j = green.ColumnNames.ToList().IndexOf(name);
    var size = green.ClassSizes[j].Evaluate(3);
    var value = characters[cuspidal, j].Evaluate(3);
    Console.WriteLine($"{name} has size {size}, Green value {green[row, j].Evaluate(3)} and cuspidal value {value}");
}
// 311(11) has size 480, Green value 10 and cuspidal value 0
// 311(2) has size 240, Green value 4 and cuspidal value 3
```

The two columns have Jordan partition (3,1,1). Their suffixes identify
distinct component classes, recorded in `Classes` alongside the common
geometric class index. In ranks two and higher, `RowBipartitions` gives
the signed cycle types in each relative Weyl group. The prefix `B2`
indicates relative rank two. SO(9) also has a cuspidal row `B0:|`.

The character rows include symbols of every positive odd defect that
occurs at the given rank. In odd characteristic only the principal
Springer series supplies the almost characters for the family Fourier
transform. For example, SO(5) has five Green rows and six character
rows, including the cuspidal character of degree q(q − 1)²/2.

SO(3) follows TsChevie’s type A₁ convention. Both axes use the labels
`11` and `2` and the corresponding partitions of two. Use `RowPartitions`
for both tables in this rank. The Steinberg character precedes the
trivial character.

### Odd-dimensional Spin in odd characteristic

Use `GreenTable.Spin(2 * n + 1)` and `UnipotentValues.Spin(2 * n + 1)`
for the simply connected group of type B. Spin(3) uses the A₁ labels
of Sp(2), with the Steinberg character first. From rank two, the Green
rows inflated from SO precede the faithful series labeled `spin[-1]`.
A Jordan partition with distinct odd parts retains the covering
involution z. The identity component class splits into two lifts
`(1)` and `(z)` of equal size. Each noncentral lift keeps its SO class
size. Faithful rows have opposite values on the two central lifts
and vanish on the noncentral lifts.

All unipotent characters have trivial central character. Their rows
follow the SO symbol order and take equal values on the central lifts.
The faithful Springer series add no character rows. For Spin(5, 9),
the cuspidal character below takes the value (q − q²)/2 on both lifts.
The Green entry uses v = √q. At q = 9, substitute v = 3 in the
Green polynomial and q = 9 in the character and class size polynomials.

```csharp
using System;
using System.Linq;
using Chevie;

const int v = 3;
const int q = v * v;
var table = GreenTable.Spin(5);
var characters = UnipotentValues.Spin(5);
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
var row = table.RowNames.ToList().IndexOf("spin[-1]:B1:1|");
foreach (var name in new[] { "221(1)", "221(z)" })
{
    var column = table.ColumnNames.ToList().IndexOf(name);
    var size = table.ClassSizes[column].Evaluate(q);
    var value = table[row, column].InV.Evaluate(v);
    var character = characters[cuspidal, column].Evaluate(q);
    Console.WriteLine($"{name} has size {size}, Green value {value} and cuspidal value {character}");
}
// 221(1) has size 3280, Green value 270 and cuspidal value -36
// 221(z) has size 3280, Green value -270 and cuspidal value -36
```

### Odd-dimensional SO in characteristic two

Pass the odd dimension 2n + 1 to `GreenTable.SOCharacteristicTwo` and
`UnipotentValues.SOCharacteristicTwo`.
Quotienting by the radical line of the polar form gives a symplectic
space of dimension 2n. For q a power of two, this action identifies
SO(2n + 1, q) with Sp(2n, q). The column partitions therefore sum to
2n. Green entries, class sizes and epsilon markings agree with
`GreenTable.SpCharacteristicTwo(2 * n)`.

All Springer series contribute to the character values. The ordered
character symbols and values agree with `UnipotentValues.SpCharacteristicTwo(2 * n)`.
Green rows retain type B labels from rank two. SO(3) uses `11` and `2`
on both axes, with the Steinberg character first.

In SO(5), the columns `22` and `(22)` have the same partition. Parentheses
around the pair mark epsilon zero, also recorded as a single 2 in
`EpsilonZeroParts`. The cuspidal character distinguishes these classes.

```csharp
using System;
using System.Linq;
using Chevie;

var table = GreenTable.SOCharacteristicTwo(5);
var characters = UnipotentValues.SOCharacteristicTwo(5);
var row = table.RowNames.ToList().IndexOf("B2:1,1|");
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
foreach (var name in new[] { "22", "(22)" })
{
    var column = table.ColumnNames.ToList().IndexOf(name);
    var marked = table.EpsilonZeroParts[column].Contains(2);
    var size = table.ClassSizes[column].Evaluate(4);
    var green = table[row, column].Evaluate(4);
    var value = characters[cuspidal, column].Evaluate(4);
    Console.WriteLine($"{name} (epsilon zero = {marked}) has size {size}, Green value {green} and cuspidal value {value}");
}
// 22 (epsilon zero = False) has size 3825, Green value 9 and cuspidal value 2
// (22) (epsilon zero = True) has size 255, Green value 25 and cuspidal value -6
```

### Split even-dimensional SO in odd characteristic

Use `GreenTable.SOPlus(2 * n)` and `UnipotentValues.SOPlus(2 * n)` for
the split quadratic space in dimension 2n, starting at dimension four.
The Green table includes every generalized Springer series. From rank
four, principal rows have prefix `D` and an even number of negative
cycles. The other rows have prefix `B` with the relative rank.

A very-even Jordan partition has only even parts, each of even multiplicity.
It gives two geometric classes with equal sizes. Their labels end in
`+` and `-`. A separate pair of labels, `#0` and `#1`, distinguishes the
two Weyl classes for an all-positive cycle type with only even lengths.
`RowDegeneracies` records these indices. The following example shows how
a split Green row and a pair of unipotent characters distinguish the two
classes with partition (4,4). The constituent taking a nonzero value
on the `+` class can change with rank, so select rows and columns by
their full labels.

Character rows use symbols of defect divisible by four. When both beta
sets agree, `RowSymbols` gives the same pair for two characters. Use
`RowDegeneracies` to distinguish their constituents 0 and 1. In ranks
at least four, their names also end in `#0` and `#1`.

```csharp
using System;
using System.Linq;
using Chevie;

var table = GreenTable.SOPlus(8);
var row = table.RowNames.ToList().IndexOf("D4:4|#0");
var characters = UnipotentValues.SOPlus(8);
var first = characters.RowNames.ToList().IndexOf("(2|2)#0");
var second = characters.RowNames.ToList().IndexOf("(2|2)#1");
foreach (var label in new[] { "44+", "44-" })
{
    var column = table.ColumnNames.ToList().IndexOf(label);
    var a = characters[first, column].Evaluate(3);
    var b = characters[second, column].Evaluate(3);
    Console.WriteLine($"{label} gives Green value {table[row, column].Evaluate(3)} and character values {a}, {b}");
}
// 44+ gives Green value -8 and character values 0, 9
// 44- gives Green value 10 and character values 9, 0
```

SO⁺(4) uses A₁ × A₁ labels. Its two classes of partition (2,2) are
`11,2` and `2,11`. The characters `11\otimes 2` and `2\otimes 11` retain
their constituent indices. SO⁺(6) uses A₃ labels and partitions of four
for character rows, principal Green rows and columns. Its order-two
Green series has partitions of two. Read `RowPartitions` in this
dimension. In other dimensions use `RowBipartitions` for Green rows
and `RowSymbols` with `RowDegeneracies` for characters.
The dimension-two torus lies outside this factory's domain.

### Split even-dimensional SO in characteristic two

Use `GreenTable.SOPlusCharacteristicTwo(2 * n)` and
`UnipotentValues.SOPlusCharacteristicTwo(2 * n)` for n ≥ 2. Evaluate
the polynomials at a power of two. From rank four, parentheses around
equal even blocks mark epsilon zero. The two geometric classes of a
periodic symbol have suffixes `+` and `-`. For example, `44`, `(44)+`
and `(44)-` all have partition (4,4). Only the last two have a 4 in
`EpsilonZeroParts`. A suffix such as `(11)` or `(2)` after `62`
identifies a rational form within one geometric class.

```csharp
using System;
using System.Linq;
using Chevie;

var table = GreenTable.SOPlusCharacteristicTwo(8);
var row = table.RowNames.ToList().IndexOf("D4:4|#0");
var characters = UnipotentValues.SOPlusCharacteristicTwo(8);
var labels = characters.RowNames.ToList();
var first = labels.IndexOf("(2|2)#0");
var second = labels.IndexOf("(2|2)#1");
var columns = table.ColumnNames.ToList();
foreach (var name in new[] { "44", "(44)+", "(44)-" })
{
    var column = columns.IndexOf(name);
    var size = table.ClassSizes[column].Evaluate(2);
    var pair = (characters[first, column].Evaluate(2), characters[second, column].Evaluate(2));
    Console.WriteLine($"{name} has size {size}, Green value {table[row, column].Evaluate(2)} and character values {pair}");
}
// 44 has size 2721600, Green value 1 and character values (0, 0)
// (44)+ has size 907200, Green value -3 and character values (0, 4)
// (44)- has size 907200, Green value 5 and character values (4, 0)
```

All Springer series contribute to the character table. In dimension eight,
the cuspidal character `(0,1,2,3|)` takes values q²/2 and −q²/2 on
`62(11)` and `62(2)`, respectively. `RowDegeneracies` distinguishes the
two constituents of an equal-row symbol. Their order relative to the
`+` and `-` classes depends on the rank.

SO⁺(4) uses four A₁ × A₁ labels on both axes. Its columns `11,2`
and `2,11` retain the marked pair of blocks of size two.
SO⁺(6) uses A₃ partitions of four on both axes, with no epsilon marks.
Only the principal Springer series occurs in these two ranks.

### Nonsplit even-dimensional SO in odd characteristic

Use `GreenTable.SOMinus(2 * n)` and `UnipotentValues.SOMinus(2 * n)` for
the nonsplit quadratic space of dimension 2n, starting at dimension four.
From rank four, principal Green rows have prefix `2D` and an odd
number of negative cycles. The other series use prefix `B` and the relative rank.
Frobenius exchanges the two geometric classes of each very-even
partition. Neither class occurs in the rational table, and
`RowDegeneracies` is empty.

Character rows in ranks four and higher use symbols of defect two
modulo four. The first nonprincipal character occurs in SO⁻(18), with
symbol `(0,1,2,3,4,5|)`. In SO⁻(8, 3), the two rational forms of
(3,3,1,1) have equal size. Both tables distinguish them.

```csharp
using System;
using System.Linq;
using Chevie;

var table = GreenTable.SOMinus(8);
var row = table.RowNames.ToList().IndexOf("2D4:1,1,1|1");
var characters = UnipotentValues.SOMinus(8);
var character = characters.RowNames.ToList().IndexOf("(1,2,3|0)");
foreach (var name in new[] { "3311(11)", "3311(2)" })
{
    var j = table.ColumnNames.ToList().IndexOf(name);
    var value = characters[character, j].Evaluate(3);
    Console.WriteLine($"{name} has Green value {table[row, j].Evaluate(3)} and character value {value}");
}
// 3311(11) has Green value 124 and character value 0
// 3311(2) has Green value 160 and character value 27
```

In SO⁻(4), Frobenius exchanges the two A₁ factors. The character rows are
`11` and `2`. The Green table adds a `cuspidal` row. SO⁻(6) uses unitary
A₃ character labels and partitions of four on the class axis. Its Green
table adds an order-two series with partitions of two. Read `RowPartitions`
in dimensions four and six. In larger dimensions use `RowBipartitions`
for Green rows and `RowSymbols` for characters.

## Symplectic tables

Pass twice the symplectic rank. Choose the group and characteristic before
evaluating any entries. Each pair of Green and character tables shares
the same rational columns, including class sizes and Jordan partitions.
The row indices belong to different bases. The examples below look up
rows and columns by their labels and run independently.

### Sp in odd characteristic

```csharp
using System;
using System.Linq;
using Chevie;

var green = GreenTable.Sp(4);
var characters = UnipotentValues.Sp(4);
var row = green.RowNames.ToList().IndexOf("C1:1|");
var regular = green.ColumnNames.ToList().IndexOf("4(11)");
Console.WriteLine(green[row, regular]);                 // v
Console.WriteLine(green[row, regular].InV.Evaluate(3)); // 3

var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
var identity = Enumerable.Range(0, characters.ColumnNames.Count)
    .Single(j => characters.ColumnPartitions[j].All(part => part == 1));
Console.WriteLine(characters[cuspidal, identity].Evaluate(9)); // 288
```

Both evaluations use the field of order 9. Green entries use v = √q,
so `InV.Evaluate(3)` sets v = 3. The coefficient `InV[k]` multiplies
q^(k/2). Character values and class sizes take q directly. The Sp(4)
cuspidal degree is q(q − 1)²/2. The identity is at column 2 here, and
its position can change with dimension.

Green rows follow generalized Springer series order. `RowBipartitions`
gives the positive and negative cycle lengths in each relative Weyl
group. For characters, only the principal series supplies the almost
characters. The family Fourier transform produces all character rows,
including cuspidal ones. `RowSymbols` gives their two increasing sets
of entries in order of positive odd defect.

In rank one the tables use type A labels `11` and `2` and expose their
partitions in `RowPartitions`. The odd-characteristic Sp(2) Green table
also has a `cuspidal` row with an empty partition.

### GSp in odd characteristic

```csharp
using System;
using System.Linq;
using Chevie;

var green = GreenTable.GSp(4);
var characters = UnipotentValues.GSp(4);
var column = green.ColumnNames.ToList().IndexOf("211");
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
Console.WriteLine(string.Join(", ", green.ColumnNames)); // 22(11), 22(2), 1111, 211, 4
Console.WriteLine(green.ClassSizes[column].Evaluate(3)); // 80
Console.WriteLine(characters[cuspidal, column].Evaluate(3)); // -3
```

Only Springer series on which the Sp center acts trivially descend to
GSp. All entries use integral powers of q. The character labels agree
with Sp in the same dimension. The two Sp(4) classes of type (2,1,1)
fuse into one GSp(4) class of size q⁴ − 1, with cuspidal value (q − q²)/2.
The two regular classes also fuse, while the two forms of (2,2) remain
distinct. GSp(2) is GL(2).

### Adjoint PSp in odd characteristic

Both `GreenTable.PSp` and `UnipotentValues.PSp` follow TsChevie’s
`rootdatum('psp', 2*n)`. The rational points of this adjoint group
form PGSp(2n, q). For odd q the finite image PSp(2n, q) = Sp(2n, q)/{±I}
has index two in PGSp.
Conjugation within that subgroup can distinguish classes that fuse
in the full group. For example, at n = 1 and q = 3 the finite image
has two regular classes of size 4. The adjoint table has one of size 8.
Neither factory computes a table for the index-two subgroup.

```csharp
using System;
using System.Linq;
using Chevie;

var adjoint = GreenTable.PSp(2);
var regular = adjoint.ColumnNames.ToList().IndexOf("2");
Console.WriteLine(string.Join(", ", adjoint.ColumnNames)); // 11, 2
Console.WriteLine(adjoint.ClassSizes[regular].Evaluate(3)); // 8

var characters = UnipotentValues.PSp(4);
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
var column = characters.ColumnNames.ToList().IndexOf("211");
Console.WriteLine(characters.ClassSizes[column].Evaluate(3)); // 80
Console.WriteLine(characters[cuspidal, column].Evaluate(3));  // -3
```

The surviving Springer series have trivial action of the Sp center.
The scalar torus quotient from GSp to the adjoint group preserves
unipotent class sizes and Green values. Unipotent characters of GSp
are trivial on scalar matrices, so they descend to PGSp with the same
values. Both tables use the rational class order of `GreenTable.GSp`.

### Sp in characteristic two

```csharp
using System;
using System.Linq;
using Chevie;

var green = GreenTable.SpCharacteristicTwo(4);
var characters = UnipotentValues.SpCharacteristicTwo(4);
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
foreach (var j in Enumerable.Range(0, green.ColumnNames.Count))
{
    if (!green.ColumnPartitions[j].SequenceEqual(new[] { 2, 2 })) continue;
    Console.WriteLine($"{green.ColumnNames[j]} gives {characters[cuspidal, j].Evaluate(4)}");
}
// 22 gives 2
// (22) gives -6
```

Here `22` and `(22)` have different geometric indices in `Classes`.
Parentheses around a block mark epsilon zero. `EpsilonZeroParts` lists
each marked size once per pair. The suffixes in `4(11)`
and `4(2)` distinguish rational forms of one geometric class.

Every Springer series contributes to the character calculation.
Each receives its power of q before the family Fourier transform.
The cuspidal row takes values q/2 on `22` and (q − q²)/2 on `(22)`.
Use a power of two for q when evaluating entries or class sizes.

### GSp in characteristic two

```csharp
using System;
using System.Linq;
using Chevie;

var green = GreenTable.GSpCharacteristicTwo(4);
var characters = UnipotentValues.GSpCharacteristicTwo(4);
var row = green.RowNames.ToList().IndexOf("C0:|");
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
var regular = green.ColumnNames.ToList().IndexOf("4(2)");
Console.WriteLine(green[row, regular].Evaluate(2));           // -2
Console.WriteLine(characters[cuspidal, regular].Evaluate(2)); // -1
Console.WriteLine(characters.ClassSizes[regular].Evaluate(2)); // 90
```

Over a finite field of even order every multiplier has a unique square
root. Dividing a similitude by this scalar gives an isometry with the
same conjugation action. The rational Sp classes therefore stay separate
in GSp, with the same sizes and epsilon markings. Both groups use the
same Springer series, character symbols and family Fourier transform.

In dimension four the cuspidal Green row takes values q and −q on
`4(11)` and `4(2)`. The cuspidal character takes q/2 and −q/2 on
those classes. On the epsilon-zero class `(22)` its value is (q − q²)/2.

### Adjoint PSp in characteristic two

`GreenTable.PSpCharacteristicTwo` uses the same adjoint root datum as
`GreenTable.PSp`. For even q every projective similitude has a unique
symplectic representative, so Sp(2n, q) maps isomorphically onto
PGSp(2n, q). The Green and character tables retain all rational Sp
classes, their sizes and their epsilon markings. Character rows use
the same symbols and family Fourier transform as Sp.

```csharp
using System;
using System.Linq;
using Chevie;

var green = GreenTable.PSpCharacteristicTwo(4);
var characters = UnipotentValues.PSpCharacteristicTwo(4);
var row = green.RowNames.ToList().IndexOf("C0:|");
var cuspidal = characters.RowNames.ToList().IndexOf("(0,1,2|)");
var regular = green.ColumnNames.ToList().IndexOf("4(2)");
var marked = green.ColumnNames.ToList().IndexOf("(22)");
Console.WriteLine(green.ClassSizes[regular].Evaluate(4));     // 30600
Console.WriteLine(green[row, regular].Evaluate(4));           // -4
Console.WriteLine(characters[cuspidal, regular].Evaluate(4)); // -2
Console.WriteLine(characters[cuspidal, marked].Evaluate(4));  // -6
```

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

## Source layout

The public namespace is `Chevie`. Class inputs, ordinary values and
selector transport have separate source folders.

| Folder under `src/Chevie` | Responsibility |
| --- | --- |
| `Classes/Sp`, `Classes/GSp`, `Classes/PGSp`, `Classes/SOOdd`, `Classes/SOEven`, `Classes/OEven` | Supplied Jordan profiles, rational labels and group-specific torus facades |
| `Classes/Tori` | Shared torus charts, signed-cycle matching and local Sp/type-A Green providers |
| `Ordinary/Sp`, `Ordinary/GSp`, `Ordinary/SOOdd`, `Ordinary/SOEven` | Ordinary series, localized Fourier/Jordan terms and group-specific value APIs |
| `Selection/Spin`, `Classes/Spin` | Spin and GSpin orbit profiles, signed SO projections, central transport, finite Spin image classes and ordinary character spectra |
| `Selection/OOdd`, `Selection/GOOdd` | Odd-dimensional isometry signs, finite projective images and similitude scalar coordinates over the SO families |
| `Ordinary/OEven`, `Selection/OEven` | Full isometry characters, ordered SO restrictions, reversing traces and exact marked replay |
| `Ordinary` | Shared Jordan degrees, determinant collection, exact phase pairing and symbol Fourier machinery |
| `Selection` | Family identity encoding, lazy streams, term windows and typed selector bindings |
| `Specialization` | Validated isometry and similitude marks, immutable replay inputs and exact cyclotomic phase pairing |

GL, GU, Sp, GSp, PSp, PGSp, SO and O selectors share the native versioned group-key and
family-suffix encoding. Fixed field branches remain part of their
existing scopes. Determinant presentations retain their separate
central-lattice ID conventions. Existing exact fixtures check replay
and label order across these boundaries.

Named class inputs are copied with ordinal name matching before
validation and phase pairing. GSp and PGSp share one immutable validated
specialization snapshot, including the complete GSp determinant and
multiplier digits. Representative replay checks the native family IDs
and chart before reusing those marks. PGSp validates its additional
decorated scalar stratum when constructing the representative. Raw-input
calls perform the same domain checks before evaluation. The generic
argument evaluator retains exact Frobenius, norm and fixed-power
arithmetic; mathematical providers keep their group conventions.

The classical coverage table distinguishes ordinary evaluation from
unipotent tables. GSp has Green and unipotent table factories and an
odd-characteristic fixed-multiplier Jordan catalog. GSp character catalogs
expose exact degrees and multiplier twists. Their supplied-class expressions
retain both multiplier branches and nonuniform terms, and specialize exactly
at supplied class and dual marks. Native class-ID replay, ordered term pages
and immutable marked points reuse that engine through the common selector.

## Acknowledgments

The Green and character tables follow Elad Zelingher’s
[TsChevie](https://github.com/darkl/TsChevie). We also thank Meinolf Geck
for PyCox and Meinolf Geck, Gerhard Hiss, Frank Lübeck, Gunter Malle,
Götz Pfeiffer and Jean Michel for CHEVIE. [PROVENANCE.md](PROVENANCE.md)
lists the source revisions, references and license notices.
