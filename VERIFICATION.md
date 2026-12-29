# Verification

Run `bash eng/verify.sh` with the .NET 10 SDK. The script runs the source
tests, packs the library, installs it into a fresh cache and repeats the
tests against that package. It then runs the package-only QuickStart
and the symplectic and orthogonal class, character, value and selector examples.
[GitHub Actions](.github/workflows/ci.yml) runs the same script.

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
| `0.1.0-alpha.9` | 126 source/package tests including shared GL and GU class conventions and read-only Sp labels |
| `0.1.0-alpha.10` | 138 source/package tests including odd-characteristic Sp character values and a cuspidal Sp(4) example |
| `0.1.0-alpha.11` | 150 source/package tests including characteristic-two Sp Green tables and a package-only Sp(4) example |
| `0.1.0-alpha.12` | 162 source/package tests including characteristic-two Sp character values and a package-only cuspidal Sp(4) example |
| `0.1.0-alpha.13` | 174 source/package tests including odd-characteristic GSp Green tables and a package-only GSp(4) example |
| `0.1.0-alpha.14` | 185 source/package tests including odd-characteristic GSp character values and a package-only GSp(4) example |
| `0.1.0-alpha.15` | 186 source/package tests including shared symplectic class checks and rank-one label conventions |
| `0.1.0-alpha.16` | 197 source/package tests including characteristic-two GSp Green tables and a package-only GSp(4) example |
| `0.1.0-alpha.17` | 208 source/package tests including characteristic-two GSp character values and a package-only GSp(4) example |
| `0.1.0-alpha.18` | 220 source/package tests including odd-characteristic adjoint PSp Green tables and a package-only rank-one example |
| `0.1.0-alpha.19` | 231 source/package tests including odd-characteristic adjoint PSp character values and a package-only PGSp(4, 3) example |
| `0.1.0-alpha.20` | 242 source/package tests including characteristic-two adjoint PSp Green tables and a package-only PGSp(4, 4) example |
| `0.1.0-alpha.21` | 253 source/package tests including characteristic-two adjoint PSp character values and a package-only PGSp(4, 4) example |
| `0.1.0-alpha.22` | 253 source/package tests with rank-one label and read-only partition checks extended to the GSp and PGSp factories |
| `0.1.0-alpha.23` | 267 source/package tests including split odd-dimensional SO Green functions and a package-only SO(5, 3) example |
| `0.1.0-alpha.24` | 282 source/package tests including odd-dimensional SO character restrictions and a package-only SO(5, 3) example |
| `0.1.0-alpha.25` | 296 source/package tests including split even-dimensional SO Green functions and a package-only SO⁺(8, 3) example |
| `0.1.0-alpha.26` | 310 source/package tests including split even-dimensional SO character values and a package-only SO⁺(8, 3) example |
| `0.1.0-alpha.27` | 326 source/package tests including nonsplit even-dimensional SO Green functions and a package-only SO⁻(8, 3) example |
| `0.1.0-alpha.28` | 340 source/package tests including nonsplit even-dimensional SO character values and the first defect-six character |
| `0.1.0-alpha.29` | 340 source/package tests with shared type D symbol construction and unchanged orthogonal fixtures |
| `0.1.0-alpha.30` | 354 source/package tests including odd-dimensional SO Green tables in characteristic two and an SO(5, 4) example |
| `0.1.0-alpha.31` | 368 source/package tests including odd-dimensional SO character values in characteristic two and an SO(5, 4) cuspidal example |
| `0.1.0-alpha.32` | 382 source/package tests including split even-dimensional SO Green tables in characteristic two and an SO⁺(8, 2) example |
| `0.1.0-alpha.33` | 396 source/package tests including split even-dimensional SO character values in characteristic two and an SO⁺(8, 2) character pair |
| `0.1.0-alpha.34` | 411 source/package tests including odd-dimensional Spin Green tables and a Spin(5, 9) example |
| `0.1.0-alpha.35` | 426 source/package tests including odd-dimensional Spin character values and the Spin(5, 9) cuspidal character |
| `0.1.0-alpha.36` | 426 source/package tests with shared low-rank SO⁺ ordering in characteristic two and consolidated Spin class projection |
| `0.1.0-alpha.37` | 452 source/package tests including rational Jordan classes and a mixed GL(4, 3) example |
| `0.1.0-alpha.38` | 478 source/package tests including unipotent characters on supplied GL classes and a mixed GL(6, 3) example |
| `0.1.0-alpha.39` | 509 source/package tests including formal GL Deligne–Lusztig values and a mixed GL(6) expression |
| `0.1.0-alpha.40` | 544 source/package tests including GL ordinary character expressions and a GL(3) example |
| `0.1.0-alpha.41` | 558 source/package tests including symbolic PGL descent and a PGL(2) cuspidal example |
| `0.1.0-alpha.42` | 558 source/package tests with shared GL orbit validation and torus matching, plus strict API compatibility with alpha.41 |
| `0.1.0-alpha.43` | 578 source/package tests including irreducible SL restrictions and split guards |
| `0.1.0-alpha.44` | 595 source/package tests including PSL descent and central translates |
| `0.1.0-alpha.45` | 625 source/package tests including ordered SL constituents and exact Gauss products |
| `0.1.0-alpha.46` | 652 source/package tests including ordered PSL descent and determinant mark transport |
| `0.1.0-alpha.47` | 674 source/package tests including GU Jordan classes and signed Frobenius orbit conditions |
| `0.1.0-alpha.48` | 674 source/package tests including equivalent dual exponents for all ordered SL rows and API compatibility with alpha.47 |
| `0.1.0-alpha.49` | 707 source/package tests including unipotent character values on supplied GU classes |
| `0.1.0-alpha.50` | 750 source/package tests including formal GU Deligne–Lusztig expressions |
| `0.1.0-alpha.51` | 804 source/package tests including ordinary GU character expressions |
| `0.1.0-alpha.52` | 824 source/package tests including ordinary PGU descent and norm-one scalar checks |
| `0.1.0-alpha.53` | 849 source/package tests including irreducible GU restrictions to SU |
| `0.1.0-alpha.54` | 849 source/package tests and API compatibility with alpha.53 after the unitary character cleanup |
| `0.1.0-alpha.55` | 870 source/package tests including PSU descent of irreducible GU restrictions |
| `0.1.0-alpha.56` | 907 source/package tests including ordered SU constituents and exact regular scalars |
| `0.1.0-alpha.57` | 942 source/package tests including ordered PSU descent and Hermitian origin changes |
| `0.1.0-alpha.58` | 1010 source/package tests including odd-characteristic Sp Jordan profiles and class invariants |
| `0.1.0-alpha.59` | 1074 source/package tests including signed Sp torus expressions and rational Green factors |
| `0.1.0-alpha.60` | 1074 source/package tests and API compatibility with alpha.59 after consolidating signed torus charts |
| `0.1.0-alpha.61` | 1106 source/package tests including unipotent character values on Sp Jordan classes for odd q |
| `0.1.0-alpha.62` | 1167 source/package tests including regular toral Sp expressions and marked orbit checks |
| `0.1.0-alpha.63` | 1221 source/package tests including Sp ordinary rows with GL and GU dual factors |
| `0.1.0-alpha.64` | 1273 source/package tests including Sp ordinary rows with uniform residual factors |
| `0.1.0-alpha.65` | 1373 source/package tests including nonuniform residual Sp rows and paired local traces |
| `0.1.0-alpha.66` | 1432 source/package tests including Sp argument order, mark order and expansion limits |
| `0.1.0-alpha.67` | 1528 source/package tests including ordered Sp characters with uniform dual −1 factors |
| `0.1.0-alpha.68` | 1622 source/package tests including the full dual −1 Fourier transform for Sp |
| `0.1.0-alpha.69` | 1729 source/package tests including simultaneous nonuniform Sp factors at dual ±1 |
| `0.1.0-alpha.70` | 1812 source/package tests including exact Sp character specialization on marked classes |
| `0.1.0-alpha.71` | GL and GU selector profiles and symbolic expressions against the pinned TypeScript API |
| `0.1.0-alpha.72` | Exact GL and GU specialization through native expressions and family selectors |
| `0.1.0-alpha.73` | Arbitrary-precision GL and GU family counts and attainable type A determinant field branches |
| `0.1.0-alpha.74` | Compressed determinant profiles, ordered marks and exact family counts across type A central quotients |
| `0.1.0-alpha.75` | Canonical determinant representatives, signed lift compression and central torus normalization |
| `0.1.0-alpha.76` | Ordered determinant projectors, symbolic Gauss cases, central phases and exact marked values |
| `0.1.0-alpha.77` | Replayable type A term pages and direct determinant specialization with central turns or Smith digits |
| `0.1.0-alpha.78` | Reciprocal Sp and odd SO family catalogs, centralizers and selected Sp values at odd q |
| `0.1.0-alpha.79` | Ordinary odd SO Jordan values, nonuniform local traces, spinor phases and exact marked specialization |
| `0.1.0-alpha.80` | Split and nonsplit even SO class orientation, component stabilizers and exact oriented torus transport |

Coxeter tests include all crystallographic families through E8, rank-zero and
low-rank boundaries, arbitrary finite Cartan matrices, reordered bases, products,
exact large orders, generator relations, enumeration limits, and immutable
coordinates. Enumeration checks cover all elements of A3, B3, G2, and D4. Every
Bruhat comparison in A3, B3, and G2 is checked against explicitly constructed
subwords. Unsupported infinite Cartan matrices are rejected.

The ranges below describe the reference data. The table algorithms
generate partitions and symbols from the input dimension and have no
fixture-based rank limit.

## Selector field conditions and determinant families

The count and branch fixtures use TsChevie
`d0a523d82136a27f9014f6aaf1b7adbd89ab2dbf`. Build a clean checkout of
this revision, set `TSCHEVIE` to that directory and run

```sh
node eng/oracles/selector-fields.mjs "$TSCHEVIE"
node eng/oracles/determinant-families.mjs "$TSCHEVIE"
node eng/oracles/determinant-representatives.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~SelectorFieldTests|FullyQualifiedName~TypeABranchTests|FullyQualifiedName~DeterminantFamilyTests|FullyQualifiedName~DeterminantRepresentativeTests'
```

The 52 GL and GU profiles in dimensions 2 and 4 compare every coefficient
of the multiplicity polynomial and the exact count on both sides. Sizes
include 2¹²⁷, the prime 2⁶¹ − 1 and its square. The determinant cases compare
42 ordered branch identifiers, the kernel and determinant indices, and
admission at 17 prime powers per branch. The TypeScript selector distinguishes
a count of zero on an admitted field from an exception outside the branch.

The 400 ordered determinant families cover 11 catalogs in dimensions
2 through 4. Tests compare the compressed slots, translation permutations,
marks, capacities, degrees, centralizers and multiplicities coefficient
by coefficient. Each family count is checked at a small field and its
81st power. The generator checks unique finite representative keys and
counts per family for the eight special, adjoint and central catalogs.
The three projective images use the public selector's descent. A separate
test checks the character degrees and class sizes of PSL(2, 5) against A₅.

The sum of squared degrees and the sum of class sizes, each weighted
by multiplicity, both recover the group order as polynomial identities.
Tests also check uniqueness of the series and label pairs, equality of
the total row and class counts, every attainable dimension-four branch
of the six named groups, a unitary dimension-six central quotient and
a rank-one presentation with a sheared central basis.

The finite representative fixtures contain 363 characters and 363
classes in 15 catalogs. For the four PSL and PSU catalogs the generator
takes extension-zero rows and the least special lift in each central
class orbit. For the other eleven it reads the intermediate catalog
directly. Tests compare the full ordered keys, cyclic starts, expanded
exponents, central coordinates, degrees, class sizes and centralizers.
Every representative is reconstructed from its compressed starts and
from its full lift. Counts per family and the sum of class sizes in
each obstruction coset give independent checks.

Additional tests transport origins and weights through nonlifting
dimension-six examples, exercise central ties and remove the characteristic
part of a kernel of order six. Smith digit and weight tests at 2¹²⁷
and 2⁶¹ − 1 use exact integer and rational arithmetic.

## Even SO determinant orientation

The oracle is TsChevie at `f0307aafd07d9ff70b222ccb907dde8567c356fb`.
Build that checkout, set `TSCHEVIE` to it and run

```sh
node eng/oracles/so-even-orientation.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~SOEven'
```

The fixture covers all 936 ordered rational families in both forms
in dimensions 4, 6 and 8. It compares canonical SO and orthogonal
keys, connected label tuples, component orders, stabilizers, exact
multiplicity and centralizer polynomials, and counts at q = 3, 5, 9.
The class equation is checked as a polynomial identity in all six
catalogs, including families absent over small fields.

There are 2,106 symbolic torus expressions and 2,233 marked exact
values. Dimensions 4 and 6 cover every family and torus class.
Dimension 8 samples mixed classes and retains very-even fixed blocks.
The comparisons preserve the signed wF image, cyclic frame parity,
ordered coefficients and every formal character atom. The source's
actual vector root frame is bound to the C# D fork before recording
words, including in rank three.

Independent checks separate q + 1 and 1 − q on the SO(4) fork tori,
compose 2(q² + 1) and 2(1 − q²) on two very-even blocks, and test the
repeated-unitary phase reversal. They retain intrinsic nonsplit
rational labels and reject inconsistent forms, dimensions, orientations,
marks and budgets. A fifth-root specialization at q = 3¹⁰⁰ checks
that field size and reduced conductor bounds remain separate.

The algorithms are rank-independent. The finite fixture range is
rank 2–4. The public foundation provides class catalogs and oriented
Deligne–Lusztig values for odd q and dimension at least four. Even SO
ordinary irreducible rows, their dual-symbol catalogs and localized
Fourier/Jordan sums remain to be integrated.

## Ordinary odd SO character values

The reference is TsChevie at `1782610c2ca606db3adbe961dbdbd76a5e7d2315`.
Build that checkout, set `TSCHEVIE` to it and run

```sh
node eng/oracles/so-odd-values.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~SOOdd'
```

The selector fixture compares 1,227 exact symbolic expressions. It
covers every pair of SO(3) and SO(5) families, 32 SO(7) pairs, 66 SO(9)
pairs and four SO(13) component classes. The checks retain ordered
polynomial coefficients, formal arguments, quadratic powers and both
residue branches where present. They also compare 3,061 marked exact
values at q = 3, 5, 9. A direct SO(17) input checks genuine determinant
norms, their Frobenius powers and products with a marked exact value.

Independent checks recover the complete S₄ table in SO(3, 3), the two
nonuniform line-Levi coefficients (±q − 1)/2, and the defect-five
component projector 4q⁵. Regression tests restrict to the existing
unipotent tables. Guards cover class roots and Witt forms, incomplete
dimensions, collisions, wrong signed returns, cross-group IDs, the
expansion budget and validation before specializing a torus miss.

The algorithms accept arbitrary rank. These finite comparisons do
not exhaust all ranks, primary partitions or cyclotomic conductors.
Four additional marked points check q = 3¹⁰⁰, 3¹⁰¹ and
(2³¹ − 1)⁴, including both spinor residues and a fifth-root phase.
Field size and cyclotomic conductor bounds are checked separately.
The characteristic bound is 2⁵³ − 1. Arbitrary based-root-datum Type A
recognition remains a separate task.

## Spin vector character values

Alpha.119 compares 54 ordered selections with
[TsChevie f8c346a](https://github.com/darkl/TsChevie/commit/f8c346a041444ea5b225691394159fd2fdf32876).
The checks cover dimensions three through eight, both Witt forms,
all four odd residues modulo eight, both finite half-spin images
and 174 terms before and after substitution. For 53 marked points the
fixture includes both the polynomial with cyclotomic coefficients
and its value. The remaining class family is empty at the chosen q.
Run `node eng/oracles/spin-vector-values.mjs /path/to/TsChevie` after
building the pinned source to regenerate `spin-vector-values.json`.

Independent checks use the permutation actions of A₅ and A₆, the
two rulings of a split four-dimensional quadric and an elliptic torus
in Spin₃(9). Other cases check the degree at q = 3⁴², both connected
labels above a very-even negative block, ordered disconnected
constituents, source rejection, canonical starts and replay across
finite images. The package example uses the elliptic sum at q = 9.
The API baseline is alpha.118.

## Spin character spectra and central descent

Alpha.118 checks seven ordered pages with 43 symbolic entries and
42 marked points against
[TsChevie 4f39462](https://github.com/darkl/TsChevie/commit/4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7).
The fixture compares native IDs, degree and multiplicity coefficients,
affine exponents, kernel tests, fourth roots and diagonal actions.
It covers all four odd residues modulo eight, both even Witt forms
and both finite half-spin images. Build the pinned TypeScript source
and run `node eng/oracles/spin-characters.mjs /path/to/TsChevie`
to regenerate `spin-characters.json`.

Symbolic class counts and degree-square sums use the rank-one and
rank-two identifications with SL₂. Additional checks use the double
covers of A₅ and A₆, the two factor centers of split Spin₄(3), and
the four central sectors of Spin₈⁺(3). A rank-seven identity compares
odd and even proper frames. Other tests cover repeated starts at
q = 3⁶⁴, residue and kernel rejection, replay, and distinct choices of
diagonal cocycle. The package example uses consecutive starts at
q = 9 with complementary frames. The API baseline is alpha.117.

## Spin center and finite images

Alpha.117 compares exact fusion data with
[TsChevie 4f39462](https://github.com/darkl/TsChevie/commit/4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7).
The fixture covers 33 branches on 22 marked inputs, including the
cyclic order-four center, both very-even frames, changed origins,
a unitary wrap over F₉ and an inverse half-period return. The tests
compare ordered negation guards, half powers, translations,
stabilizers, class indices and exact centralizer coefficients.
Twelve class pages check 351 native IDs and labels with multiplicity
and class-size polynomials. The first admissible tuple is checked
for each of the 129 entries with a point at the selected field.

The independent split four-space check enumerates conjugation in
SL₂(3) and forms class products with each scalar kernel. Streaming
tests check group orders and replay in dimensions three and four,
including the two realizations of SL₂(9). The large-field check
binds opposite starts over F_(3¹⁰⁰). The package example follows V₀
through both frames and replays the first PΩ₄⁺(3) class. Package
compatibility uses alpha.116 as its baseline.

Build the pinned TypeScript checkout and run
`node eng/oracles/spin-fusion.mjs /path/to/TsChevie` to regenerate
`spin-fusion.json` and `spin-image-classes.json`.

## Spin vector projections and lift fibers

Alpha.116 compares 1,619 ordered profiles in 40 catalogs against
[TsChevie 4c958b1](https://github.com/darkl/TsChevie/commit/4c958b14cd759aeb6cb729f856951ec0b33d3b76).
These include dimensions three through six, both even Witt forms and
all odd residues modulo eight. The tests compare the exact centralizer
and multiplicity coefficients, ordered Cayley signs, orientations and
all four transporter and lift choices. The fixture includes 701
profiles with a marked point at the chosen field, including q = 9
and 27. Other profiles are checked for empty supply there.

Independent tests compute the transporter and covering signs in
PGL₂ and SL₂ over F₃, F₅ and F₉. They check the regular unipotent
centralizers in both forms of Spin₄ via SL₂(q) × SL₂(q) and SL₂(q²).
Class-size sums in dimensions four through six give half of SO for
each spinor norm and all of Spin for the lifts. Replay tests check
scope, orientation and immutable input marks. The package example
uses a four-class fiber and a projection outside Ω. The API and
parameter-name baseline is alpha.115.

To regenerate the exact fixture, build the pinned TypeScript
checkout and run `node eng/oracles/spin-projections.mjs /path/to/TsChevie`
from this repository.

## Spin and GSpin orbit profiles

Alpha.115 checks the shared rank-three orbit profiles against
[TsChevie 4c958b1](https://github.com/darkl/TsChevie/commit/4c958b14cd759aeb6cb729f856951ec0b33d3b76).
The twelve catalogs cover both normalized dual signs and the marked
vector side on all four residues modulo eight. The fixture checks
2,736 ordered profiles, exact capacities and multiplicities. After
sharing identical ordered pools it records 1,075 accepted tuples and
1,339 rejections. Additional coefficient checks include periods
4, 6, 8 and 9 without enumerating large catalogs.

Independent tests follow Frobenius on cyclic grids at q = 3, 5, 7,
9, 25 and 27. They compare periods one and two with both exchange
choices, including the quadratic character on the joined primary.
A direct replay at q = 3¹⁰⁰ checks a large extension without scanning
earlier residues. The package example exercises both vector and dual
profiles. The API and parameter-name baseline is alpha.114.

To regenerate the fixture, build the pinned TypeScript checkout and
run `node eng/oracles/spin-orbits.mjs /path/to/TsChevie` from this
repository.

## Isometry selection and replay

Alpha.114 checks the same signed O and finite-image fixtures as
alpha.109–113. The SO class stream and the proper component of O
use the same ordered orientation pairs. The PO and PSO image tests
check scalar stabilizers before and after proper frame transport.
Both Clifford extensions keep their native positions, including
when they have identical degrees.

Two regressions use a read-only view whose entries change after
the first read. The even O and SO selectors must evaluate exactly
the exponents they validated. Direct specialization over F₉ must
reproduce each coefficient and phase of the saved representative.

The focused source and installed-package checks include independent
four-dimensional reflection and character tests in both Witt forms
and the odd-dimensional direct product over F₃. The API and parameter
name baseline is alpha.113. The reference data and generator revisions
in the following sections are unchanged.

## Odd-dimensional O and its finite images

Alpha.113 compares `OOdd`, `POImageOdd` and `PSOImageOdd` with
TsChevie `952529d6ad27e3e27cf618d2855dde93cb8e0867`.
The 18 catalogs cover ranks 1–3, both odd residues and all three
targets. Checks include 1,432 ordered families on each side, native
IDs, sign order, input moduli, orbit capacities, multiplicities,
degrees and centralizers. Counts include 3¹⁰⁰ and 3¹⁰¹. Weighted
degree squares and class sizes each sum to the group order as
polynomials in q.

All rank-one pairs and selected higher-rank pairs give 8,616
expressions, 10,320 ordered terms and 25,848 term windows. Tests
check 14,850 marked values over fields of sizes 3, 5, 7 and 9,
including each of the 17,046 specialized coefficient and phase
pairs. To keep the fixture small, the generator samples points
whose input turns have common denominator at most 96. This is a
fixture constraint only.

Independent checks recover all 100 entries of O(3,3) from the
S₄ actions on four singular lines and their three pairings, with
the two central signs. Both images agree on the two lifts of each
class for all descending rows. A mixed rank-three example checks
the two ordered eighth-root phases over F₉ and rejects descent of
the negative central character even when the value vanishes over F₅.

Regenerate with `node eng/oracles/o-odd.mjs "$TSCHEVIE"` from the
built revision. Use the filter `FullyQualifiedName~Chevie.Tests.OOdd`
for source or package tests. The API compatibility baseline is alpha.112.

## Finite image of even O

Alpha.112 compares `POImageEven` with TsChevie
`c2b5e0797f0fb11f37b659d092ad4627fbb89b21` in ranks 2–4, both Witt
forms and both odd residues. The fixtures check 3,440 character
families and 1,832 class families in native order, including their
O lifts, scalar stabilizers, capacities and degree or centralizer
polynomials. Count checks include 3^100 and 3^101. The class sizes
sum to half the group order in each determinant component, and
the degree squares sum to the group order with multiplicities.

The 3,184 selected expressions contain 14,845 ordered terms. Tests
compare 9,552 term windows and 4,556 marked specializations over
fields of sizes 3, 5, 7 and 9, including scalar transport and replay.
Rank four includes the distinct rational labels on both fixed
four-spaces. Finite examples use free orbits of degrees at most two
and keep mixed norm-one conductors small.

The four-space reflection model over F₃ independently gives the
sizes and scalar stabilizers of all 16 split and 11 nonsplit quotient
classes. Tests over F₉ isolate the discriminant condition for a pair
of fixed lines when negation exchanges the two free roots.

Regenerate with `node eng/oracles/po-image.mjs "$TSCHEVIE"` from the
built revision. The focused filter is `FullyQualifiedName~Chevie.Tests.POImage`.
The API compatibility baseline is alpha.111.

## Even-dimensional full isometry values

Alpha.111 checks both determinant components of O±(2n,q) against
TsChevie `892791ded7757462ca32fa365c5282be3c69c1a5`. The fixture
covers all compressed pairs at rank two and selected pairs at ranks
three and five, in both Witt forms and both odd residues.
It compares 7,570 symbolic expressions, 23,030 ordered term windows
and 11,173 exact specializations. The 17,947 individual contributions
are checked by coefficient and cyclotomic phase. Rank five includes
mixed proper classes and the rational labels of the partition
(5,3,1) on either odd fixed space of a reversing class.

Independent checks over F₃ realize every signed reciprocal orbit
in dimension four. Class-size weighted row products give the
orthogonality relations for all 25 split and 22 nonsplit characters.
Over F₃ and F₉ the reflection checks use the fixed conic of singular
lines, the determinant twist and the spinor norm of the reflecting
line. The split tests also cover both very-even frames and the
signed permutations of two free pairs. These regression ranges
are separate from the rank domain n ≥ 2.

Regenerate from the built revision with
`node eng/oracles/o-even-values.mjs "$TSCHEVIE"`. The focused test
filter is `FullyQualifiedName~Chevie.Tests.OEvenValue`. The package
compatibility baseline is alpha.110.

## Even-dimensional full isometry characters

Alpha.110 compares `OrdinaryCharacterSelector.OEven` with TsChevie
`892791ded7757462ca32fa365c5282be3c69c1a5`. The fixture contains
2,916 ordinary families at ranks 2–4 over both Witt forms and both
odd residues. It checks 1,320 extension pairs and 276 induced rows,
including the ordered SO restrictions, spinor twists, native IDs,
exact degree and multiplicity coefficients and reciprocal orbit
conditions. The sum of squared degrees weighted by multiplicity
equals the order polynomial. The character and class count
polynomials agree. Field tests include 3^100, 3^101 and 2^61−1.
A separate rank-six check uses the first page only.

For an independent degree check, the four-space reflection model
over F₃ gives the class sum operators K on class functions.
By character orthogonality, the sum of (|G|/|K|) K K⁻¹ over classes
acts on a degree d character by (|G|/d)². Here K⁻¹ denotes the sum
of the inverse class. Tensoring with the determinant exchanges the
extensions in each pair and fixes the induced rows. Traces of powers
on both determinant eigenspaces determine the degree multisets for
each Clifford type, covering 25 split and 22 nonsplit characters.

Regenerate the fixture from the built revision with
`node eng/oracles/o-even-characters.mjs "$TSCHEVIE"`. The focused
test filter is `FullyQualifiedName~Chevie.Tests.OEvenCharacter`.
The package compatibility baseline is alpha.109.

## Even-dimensional full isometry classes

Alpha.109 compares `OEvenClassCatalog` with the odd-field O selector
at TsChevie `74606d63e64ec9fba7da38d7e88b0ff3bd4156cd`.
Across ranks 2–4, both Witt forms and both odd residues, the fixture
contains 1,596 proper families and 1,320 reversing families. Of the
proper families, 276 fuse two SO frames. The checks include native
IDs, ordered representatives, signed primaries, both discriminants,
exact centralizer and class-size polynomials, and orbit capacities.
Each component accounts for half the group order as a polynomial.
Realized counts include q = 3, 5, 7, 9, 3^100 and 3^101.

Regenerate from the built revision with
`node eng/oracles/o-even-classes.mjs "$TSCHEVIE"`. Independent reflection
groups in dimension four over F₃ have orders 1,152 and 1,440 and
give the complete class-size distributions in each component. The
split group has 15 proper and 10 reversing classes. The nonsplit group
has 12 proper and 10 reversing classes. These are finite regression
ranges for the general catalog. The compatibility baseline is alpha.108.

## Orthogonal scalar quotients and replay

Alpha.108 retains the GO, GSO, PGO, PSO and finite-image fixtures.
The corresponding orthogonal selection and localization sources are
unchanged between TsChevie `757b97acffbc8475539b0c9904ef0e317461a08c`
and `2e4733aa5ed5da97fcd920009ae962a97be2500c`.

The orthogonal similitude tests check fixed-multiplier counts, marked
phases and ordered restrictions. The quotient tests check scalar
stabilizers, proper orientation exchange and replay across filtered
pages. In split dimension four over F₃ the independent S₄ product
and wreath product models check all 625 adjoint PSO entries and
400 PGO entries. Separate finite-image tests use conjugacy inside
SO/{±I}. The package compatibility baseline is alpha.107.

## Finite image of even SO

Alpha.107 compares the public `PSOImageEven` selector with TsChevie
`757b97acffbc8475539b0c9904ef0e317461a08c`. In ranks 2–4, both
Witt forms and both odd residues, the fixture checks 2,644 ordered
character families and 1,342 class families, including 12 where
negation exchanges the proper frames. Both mass sums give |SO|/2
as a polynomial. Counts include 3^100 and 3^101.

The tests compare 1,328 selected expressions and 10,679 ordered
terms with exact coefficients, determinant arguments and quadratic
powers. At 1,531 points over fields of sizes 3, 5, 7 and 9 they check
cyclotomic values, the negative SO lift and immutable replay. The
standard fixture specializes mixed trace pools containing a degree-two
norm-one factor at 3 and 5 to keep the cyclotomic fields small.
Regenerate from the built source revision with
`node eng/oracles/pso-image.mjs "$TSCHEVIE"`.

Independent checks compare degrees, class sizes and ordered constituent
values for the equal-sign subgroup of S₄ × S₄ and for A₆. They also
test the two order-five classes of A₆, the split six-space spinor
norm at q = 13 and a split torus value at q = 3^100. The package
compatibility baseline is alpha.106.

## Rational adjoint PSO in even dimension

Alpha.106 uses TsChevie `757b97acffbc8475539b0c9904ef0e317461a08c`.
The public selector checks cover 4,556 character families and 1,910
class families in ranks 2–4, both Witt forms and residues 1 and 3
modulo four. They compare all native IDs and ordered lifts, including
44 families with scalar exchange. Exact counts include 3^100 and
3^101. The degree-square and class-size sums give the group order as
polynomials. Each multiplier branch accounts for half the class mass.

The differential tests cover 922 selected pairs, 3,216 ordered terms
and 1,230 marked points with a second scalar lift. They compare
polynomial coefficients, phase arguments, fixed powers, dependent
multiplier exponents and term windows before cyclotomic specialization
at q = 3, 5, 7, 9 and 27. The larger field uses at most one degree-one
class trace. To regenerate the fixture from a built source checkout, run
`node eng/oracles/pgo-selection.mjs "$TSCHEVIE" --proper`.

The split four-space tests over F₃ use S₄ × S₄ for PSO and the
wreath product S₄ wr S₂ for PGO. They check all 625 and 400 entries
respectively on both scalar lifts, with the two order-four outer
classes distinguished by multiplier. Nonsplit tests include both
orientations of the quadratic return at q = 9. A GSO character with
nontrivial scalar action is rejected even on a vanishing trace.

Focused source and installed-package checks cover both projective
selectors. The package example compares the two proper lifts and
replays a marked point. The API compatibility baseline is alpha.105.

## Full rational PGO in even dimension

Alpha.105 uses TsChevie `0aff9a341c1a38decd51762a39ba7b89f8077a5a`.
The public selector tests cover the complete ordered catalogs in ranks
2–4, both Witt forms and both odd field residues. They compare 4,180
character families and 1,946 class families, including native IDs,
the corresponding GO lift, parity capacities, fixed-space offsets,
degrees, multiplicities, centralizers and class sizes. Counts include
3^100 and 3^101. Exact degree-square and class-size sums each give
the order of the full scalar quotient.

The differential fixture contains 926 selected pairs with 3,961
ordered terms and 1,416 marked points, each with a transported
scalar lift. Coefficients are compared symbolically before checking
exact cyclotomic specializations at q = 3, 5, 7, 9 and 27. At q = 27
the routine value checks use at most one degree-one class trace to
keep cyclotomic test costs small. The symbolic and family comparisons
are independent of this sampling choice.

Independent rank-two checks use PGL₂ tensor interchange and the
field involution on PGL₂(q²), including the two reflection extensions.
They check all four chart masses, very-even labels, the coupled
unitary period and both solutions of the scalar equation. Nontrivial
central action fails even on a zero outer trace. Counts at the prime
2^61−1 and marked values at 3^100 separate the characteristic bound
from the field size. Focused source and installed-package tests cover
the public PGO selector, with SDK compatibility against alpha.104
and a package-only PGO example.

## Even-dimensional GO ordinary values

Alpha.104 fixes the source at
`63ea83a9ef4ee32df34d10d5e8aa252e7d74962f`.
Exact public-entry-point tests were added before implementation;
the initial build failed on the missing GO value types and methods.
The fixture compares 4,286 selected pairs and 16,722 marked inputs
over both Witt forms and odd residues in ranks 2–6. Every symbolic
coefficient, argument tree, ordered fixed power and recorded term
window is exact. Marked checks include q=9 and 27, higher-rank
nonsquare fork values, cuspidal D₄ contributions and induced zeros.

Independent tests recover the reflection Steinberg values from
the split tensor and nonsplit Frobenius models, all four quotient
characters on the multiplier/determinant charts, isotropic-plane
induction degrees and regular-return values over q², and the coupled
unitary relation at q=9 and 27. Further checks cover very-even
fusion, immutable replay, field/name/orbit validation on zeros,
scope rejection and complete budgets before term paging. A
characteristic-three field of size 3^100 specializes exactly.

Focused source and fresh-cache installed-package checks include GO,
GSO and the affected shared torus/ordinary routes. Alpha.103 API and
parameter-name compatibility, the new package example and affected
existing examples are checked. No hosted CI is required. The source
and package target remain .NET 10.

The arbitrary-rank domain is n ≥ 2 over odd fields. The finite exact
comparisons above cover ranks 2–6; they do not enumerate large groups.
Native marked characteristic and reduced-conductor limits remain
separate. Alpha.105 adds PGO descent.

## Even-dimensional GO character catalogs

Alpha.103 fixes the source at
`63ea83a9ef4ee32df34d10d5e8aa252e7d74962f`; the relevant catalog
algorithms are unchanged from 8848596. Exact fixtures were generated
before implementation, and the initial public-entry-point tests failed
on the missing API. They compare 10,568 ordered families, their GSO
restriction IDs, fixed symbols, native row and extension labels,
graph actions, exact degree/multiplicity coefficients, coordinate
relations and field capacities. The 45,900 marked sets include
unreduced unitary starts, negative omega and large characteristic-three
field powers. Counts also use the prime 2^61−1. Marked validation
retains its separate native characteristic bound.

Polynomial degree-square sums equal the full GO group order, and
character counts equal the existing class inventory. Class selection
reuses both multiplier branches and determinant components with
unchanged IDs. Independent GL2 Clifford models recover full degree
inventories for the split four-space quotient at q=3, 5, 9 and 27,
and the nonsplit Hermitian quotient at q=3, 5 and 9. Further checks
distinguish both determinant extensions, the two proper embeddings,
equal SO restrictions on multiplier induction and the ordered SO
constituents of a connected induced row.

Focused source and fresh-cache installed checks cover GO and the
affected GSO routes. Alpha.102 API and parameter-name compatibility
and the affected package examples are checked. Existing fixtures
remain unchanged. No hosted CI is required.

The native common GO vector selector has n ≥ 2. Class catalogs
separately include both planes; their ordinary selector is a distinct
source route. The algorithms use arbitrary rank and arbitrary-precision
field counts; these finite differential tests cover ranks 2–5.
GO ordinary value localization and PGO remain subsequent work.

## Orthogonal similitude cleanup

Alpha.102 consolidates the existing GO/GSO canonical profile keys,
fixed-multiplier normalization and odd orthogonal identity descriptors.
The proper GSO projection still retains its own orientation suffix and
full versus proper scalar stabilizers. Scalar/root validation remains
shared only where its invariants agree. Odd-dimensional scalar phases
and even-dimensional multiplier phases retain their existing domains.

GSO catalog and character-replay types now sit with the selection API.
Nonsquare value localization computes the immutable full-class spinor
powers once per expression when needed. Ordered term collection,
component transport, expansion limits and owned replay inputs are
unchanged. No mathematical source or exact fixture is updated.

Focused source and fresh-cache installed tests cover the five recent
orthogonal similitude rounds, including native IDs, class counts,
nonuniform marked values, term windows and immutable replay.
Alpha.101 API and parameter-name compatibility and six affected
package examples are checked; all example outputs remain unchanged.
Hosted CI is not required. GO character selectors, ordinary values
and PGO remain the next porting domains.

## Even-dimensional GO fixed-multiplier classes

Alpha.101 pins `8848596b37af839c6717847dd3969cdbbea87f59`.
The relevant GO class and selector algorithms are unchanged from
481a276. Differential fixtures were generated before implementation;
the initial C# tests failed on the missing public types.
They compare 6,450 exact ordered families in ranks 1–5, both Witt forms
and both odd residues. Checks include canonical profile keys, native
IDs, full component marks, both odd discriminants, connected-label
tuples, scalar stabilizers, signed trace capacities, centralizers and
class-size coefficients. The 4,104 source-validated lifts test the
scalar/root and orbit domain. Class counts also use q=3^100 and
3^101 with arbitrary-precision arithmetic.

Polynomial class equations are checked independently on every fixed
multiplier/determinant component. Branch, component and semisimple
filters retain original IDs. Each supplied canonical profile
round-trips without enumerating lower-rank families. Independent
plane checks enumerate only formal cyclic norm fibres in
(C_(q−1) × C_(q−1)) ⋊ C2 and C_(q²−1) ⋊ C2. They recover complete
class-size and centralizer inventories at q=3, 5, 9 and 27.
Four-space tensor/Hermitian counts, simultaneous odd discriminants,
trace-zero existence, very-even GO fusion versus separate GSO classes,
and an odd regular A1 quadratic return provide additional normalizations.
Guards cover scopes, field branches, scalar strata, native replay and
culture-independent IDs.

Focused source and fresh-cache installed tests include the affected
GSO class, character and ordinary-value routes. Alpha.100 public API
and parameter-name compatibility and the five affected package examples
are checked. Existing fixtures and prior example outputs remain
unchanged. The full verification script includes the new GOClasses
example with the other package examples. Hosted CI is not required.

The catalog and supplied-profile algorithms accept arbitrary rank
n ≥ 1. These finite comparisons cover dimensions 2–10 rather than
all primary partitions or ranks. Counts accept arbitrary-precision q;
marked validation keeps characteristic ≤ 2⁵³−1. The source common
orthogonal ordinary selector starts above the plane; rank-one class
identities use the same versioned encoding. GO character catalogs,
ordinary values and full rational PGO remain separate work.

## Even-dimensional GSO ordinary values

Alpha.100 fixes the source at
`481a276ce56b57e3a4de186a38fd93a02d811649`. Exact differential fixtures
were generated before implementation. They compare 8,380 selected pairs
coefficient by coefficient, with native character/class IDs, argument
trees, ordered fixed powers and the resolved odd residue. They include
every rank-two symbolic pair; higher-rank tests select mixed classes,
D4 nonuniform rows and paired fixed factors. Both Witt forms and
multiplier branches occur. The 27,188 recorded windows check native
term order and terminal offsets; 23,902 marked points check exact
cyclotomic values, contribution sums and immutable reopened replay.
Identical payloads share storage without removing source queries.

Independent regressions check the tensor axes of split GSO4, the
elliptic Steinberg value in nonsplit GSO4, opposite connected extensions,
Clifford restriction sums and zeros on the nonsquare coset. The ordered
D4 corrections satisfy the mod-two underlying-unipotent trace in both
forms. A mixed rank-six negative factor has a nonzero complement-spinor
correction over q=5, 7 and 9. A unitary two-cycle distinguishes the two
frames and verifies the coupled determinant/multiplier period. The
general exchange recurrence agrees with the pinned calculation at
heights zero, two and four. Invalid field branches, roots, names, marks,
dimensions and complete-expression budgets are rejected even for a
zero expression.

Focused source and fresh-cache installed-package tests exercise the
GSO, SO, GSp and characteristic-two Sp paths affected by shared helpers.
Alpha.99 public API and parameter-name compatibility and fifteen
package-only examples are checked; prior example outputs are retained.
Existing exact fixtures remain unchanged. No hosted CI is required.

The supplied-class and selected value algorithms accept arbitrary
rank n ≥ 2; the finite fixtures do not exhaust higher ranks, primary
partitions or cyclotomic conductors. Marked validation permits arbitrary
precision q with characteristic ≤ 2⁵³−1. Reduced cyclotomic conductors
must fit Int32, and the complete symbolic expansion has an explicit
budget. Dimension two uses the separate source plane selector.
Full GO/PGO and determinant-reversing ordinary values remain separate
domains.

## Even-dimensional GSO character metadata

Alpha.99 pins `481a276ce56b57e3a4de186a38fd93a02d811649`.
The relevant source route is unchanged from ff1fd766. Exact fixtures
compare 9,520 native character families in dimensions 4–10 on both
Witt forms and odd residues. They retain IDs, beta sets, fixed row
indices, spinor/embedding marks, connected extensions, graph action,
exact generic degrees, multiplicity coefficients, coordinate relations,
full/disjoint orbit conditions and count capacities. The 40,408 supplied
mark sets include negative and unreduced unitary starts, multiplier
exponents and arbitrary-precision characteristic-three powers.
Counts also include the prime 2⁶¹−1, whose marked characteristic lies
outside the native validator's range. Shared payloads preserve every
original source field and query.

Independent tests derive complete degree inventories from the four
GL2 character families and their scalar weights. They use the split
tensor quotient and nonsplit Hermitian quotient at q=3, 5, 9 and 27
where appropriate. Ordered Clifford restrictions, very-even embeddings,
quadratic multiplier lifts, lazy high-rank prefixes, immutable replay,
field/ID scope and exact unitary generator relations are checked.
Polynomial degree-square sums equal the full GSO group order, and
character counts equal the separate existing class inventory.

Focused source and fresh installed-package checks include the existing
GSO class, SO character and SO selector suites. Alpha.98 public API and
parameter-name compatibility and fourteen package-only examples are
checked. Existing exact fixtures remain unchanged. Alpha.100 adds GSO
class values; full GO/PGO remains separate work. Dimension two follows the source
plane selector. Metadata counts accept arbitrary-precision q; marked
representatives retain the source characteristic bound 2⁵³−1. Hosted CI
is not required for this focused verification.

## Even-dimensional GSO fixed-multiplier classes

Alpha.98 pins `ff1fd7664ddee8f224063f5743d8d02581f2f124`.
Exact source fixtures compare 5,702 native class families in dimensions
4–10, both vector Witt forms and both odd residues. Tests retain native
IDs, labels, rational connected tuples, multiplier square classes,
scalar stabilizers, signed trace capacities, exact multiplicity,
centralizer and individual class-size polynomials. Field counts include
nonprime q=9, 25, 27 and arbitrary-precision 3¹⁰⁰ and 3¹⁰¹.
The 3,936 source-validated phase representatives exercise both root
fields, signed returns and the decorated scalar stratum.

Independent checks enumerate only GL2(3) and GL2(5), then their
common-scalar class-pair orbits in the split four-space action. The
comparison includes the complete centralizer distribution on each
fixed multiplier. Tensor-axis tests distinguish both very-even labels;
Hermitian GL2(q²)/U1 inventories and exact q=9 root/norm phases check
the nonsplit normalization. Symbolic class-mass identities hold on
every tested dimension, form, branch and residue.

Focused source and fresh installed-package tests include the affected
SO orientation, GSp class/ordinary and scalar-negation suites. Alpha.97
API and parameter-name compatibility and thirteen package-only examples
are checked. Existing fixtures and public APIs remain unchanged.
This checkpoint covers class catalogs; it leaves even-dimensional GSO
character catalogs and ordinary localization for subsequent ports. The common source GSO route
starts at dimension four; orthogonal planes use a separate selector.
The algorithm is arbitrary rank in this domain; finite fixtures do not
independently exhaust higher ranks.
Metadata has no artificial q bound; marked phase validation retains
the source characteristic bound 2⁵³−1. Hosted CI is not needed for this
focused verification.

## Odd-dimensional GO/GSO scalar values

Alpha.97 pins `7664409cfb17da9f66d215f86ddab6884a4c3a76`.
The new scalar selectors query the actual TypeScript GO/GSO entry
points on both q modulo four branches. Exact fixtures cover all family
pairs in ranks one and two, selected mixed/nonuniform cases in ranks
three and four, and complete catalog metadata through rank four.
They compare 5,348 symbolic pairs, 17,084 native term windows and
17,776 marked values. Identical payloads are shared without removing
source queries. Metadata counts include 3¹⁰⁰ and 3¹⁰¹.

Independent checks use the complete S4×C2 character table for GO(3,3)
and GSO(3,3), with class and row marks retained in native order.
The scalar c=−1 has multiplier one but negates odd scalar-character
values. Nonprime q=9 phases, class/degree mass identities and a mixed
nonuniform package example check the scalar-times-SO normalization.
Invalid scalar periods, reciprocal periods, collisions, names, counts,
residues, scopes and zero expressions exercise validation and replay.

Focused source and installed-package checks include the existing odd
SO and reciprocal suites. Alpha.96 API and parameter-name compatibility
and twelve package-only examples are checked. Original exact fixtures
remain unchanged. The implementation is arbitrary rank; finite
fixtures do not constitute independent higher-rank table verification.
Counts have no artificial field-size bound. Marked values retain the
SO characteristic bound 2⁵³−1 and Int32 reduced-conductor limit.
Even-dimensional similitudes and disconnected orthogonal variants are
outside this slice.

## Symplectic chart maintenance

Alpha.96 preserves the exact TsChevie fixtures and public contracts of
alpha.95. The source pin remains
`6d3df4df1cd40eef374df9e6bed78001a53e66ed`. Typed profile
serialization replaces JSON string splicing while retaining native
property order and replay names. Chart validation and formal evaluation
share the same exact multiplier-root operation. Specialization copies
the original chart once; normalized dictionaries are created only for
the public normalization result. The center-trivial quotient point
owns one full exponent array with omega fixed to zero.

Characteristic-two Sp files are grouped with the corresponding
class, ordinary and selector variants. No coefficient, Fourier/Green
algorithm, family order, public signature or fixture is changed.
The 343 affected source and fresh installed-package checks include
ordered coefficients, native IDs, large-field counts, renamed charts,
immutable replay, zero-value guards and independent F8 geometry.
Alpha.95 API and parameter-name compatibility and the eleven existing
package-only example outputs are checked. Hosted CI is not required for
this maintenance verification.

## Characteristic-two PSp and PGSp

Alpha.95 pins TsChevie `6d3df4df1cd40eef374df9e6bed78001a53e66ed`.
Both native quotient catalogs are compared through rank four, including
IDs, free moduli, symbols, scalar orders and exact multiplicities and
centralizers. The fixture checks 956 exact symbolic pairs, 3,155 ordered
term windows and 2,929 marked values. Source values are queried directly;
compatible GSp profile selections supply the marked input samples.
PGSp samples include scalar-transported lifts and normalized lifts
yielding the same exact value.

Independent rank-two geometry counts all 585 F8 lines, with explicit
long-root-parabolic symbol identification. Fixed/adjacent counts give
(36,36) on a transvection and (2,1) on the marked split semisimple class,
for ordered degrees (324,260). GSp scalar twists verify multiplier
exponent four, the factor ζ7³ at mu=alpha⁶, and degree times ζ7⁶ after
squaring the scalar-transvection lift. Further checks cover class mass,
degree-square sums, arbitrary-precision field counts, immutable replay,
wrong quotient/rank/side and original-chart guards, and zero values.

Focused source and fresh installed-package checks, alpha.94 API and
parameter-name compatibility, and eleven package-only examples cover
the public entry points. Original exact fixtures remain unchanged.
The algorithm is arbitrary rank; independent geometric coverage is
finite. Complete-expansion budgets and Int32 reduced cyclotomic
conductors are explicit. No runtime oracle is used.

## Characteristic-two GSp catalogs and values

Alpha.94 pins TypeScript `6d3df4df1cd40eef374df9e6bed78001a53e66ed`.
Catalog fixtures compare ordered IDs, symbols, scalar weights, free and
omega moduli, exact multiplicities, per-multiplier class counts and full
centralizers through rank four. Counts include q=2,4,8,16 and 2¹⁰⁰.
The value fixture compares 478 exact symbolic pairs, 1,578 term windows
and 1,903 marked values. It includes all family pairs in ranks one and
two, and selected mixed, nonuniform and norm cases in ranks three and
four. Formal multiplier/root nodes are checked structurally, including
unitary determinants where collecting Sp phases first would change the
native expression.

Independent checks use GSp(2,q)=GL(2,q), the Sp×F_q^× identification,
class mass and degree-square sums in ranks one and two. A mixed
nonuniform value over F4 checks the unequal rational components,
independent omega and correctly transported scalar class lifts.
Renamed and unit multiplier charts, immutable replay, zero-expression
guards, invalid periods/names/counts and characteristic checks exercise
the public routes. Large fields retain exact small-conductor phases;
the unique root uses q/2 modulo q−1, avoiding a spurious factor of two.

Focused source and fresh installed-package checks preserve the earlier
Sp/GSp/PGSp/PSp fixtures. Alpha.93 public API and parameter-name
compatibility and ten package-only examples are checked. Tests are
finite; the implementation accepts arbitrary rank subject to its
complete-expansion budget and Int32 reduced cyclotomic conductor bound.
No runtime fixture table, field coordinates or discrete-log algorithm
is introduced. Characteristic-two quotient variants remain separate.

## Characteristic-two Sp ordinary values

Alpha.93 uses TypeScript `3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6`.
Exact symbolic checks cover all row/class family pairs in ranks one and
two, selected mixed classes in ranks three and four, proper norm and
Frobenius arguments, and the rank-six higher-series support `84(11,11)`.
The fixture contains 679 symbolic pairs, 2,260 ordered term windows and
1,422 exact marked values. Coefficients and native ordered arguments are
compared directly.
Repeated supplied/reopened checks are bounded to ranks one through four;
the expensive higher Green expansion is checked once through selection.

Independent tests recover S3 and A5 values, verify exact weighted
orthogonality for every Sp(4,2) ≅ S6 irreducible, and compare full pure
unipotent columns in ranks two and three. Mixed nonuniform norm terms
retain opposite rational-component corrections. At q = 2¹⁰² a full
degree-two class mark yields reduced phase order three, verifying that
field size and cyclotomic conductor bounds are separate.

Domain checks cover invalid fields, names, periods, colliding orbits,
short character starts, dimensions, replay scope and complete-expansion
budgets. Immutable representatives retain the original marks. Existing
odd-characteristic Sp/GSp/PGSp/PSp and catalog fixtures are preserved.
Focused source and fresh installed-package checks, alpha.92 API and
parameter-name compatibility, and nine package-only examples exercise
the public entry points. No runtime oracle or finite-field coordinate
algorithm is added.

## Characteristic-two Sp catalog foundations

Alpha.92 pins `3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6` for the
new Sp Jordan and ordinary metadata. Exact tests compare complete
ordered row/class catalogs in ranks one through four, all native IDs,
primary partitions, fixed symbols, epsilon and rational-component
marks, degrees, centralizers and multiplicity coefficients. Distinct
trace-orbit counts are checked in both signs through degree eight.
Mixed/repeated class fixtures extend through rank six.

Independent low-rank degree and class-size checks use S3, A5,
SL(2,8) and S6. Polynomial degree-square and class-size masses in rank
two both equal the group order. Epsilon-marked `(22)` remains distinct
from `22`; regular labels `4(11)` and `4(2)` have distinct components
and equal centralizer 2q². Repeated colored primary factors share the
same finite trace pools.

Tests reject odd fields, non-prime-powers, short or intersecting
reciprocal orbits and stale IDs. Both even and odd starts in an odd
torus modulus are accepted when the orbit is full. Counts and orbit
validation use q = 2¹⁰⁰ without cyclotomic construction; rank-twenty
prefix pages construct no ordinary value expansion. Existing odd-field
Sp/GSp/PGSp/PSp catalog and value regressions retain their fixtures.

Focused source and fresh installed-package checks exercise these
entry points; API and parameter-name compatibility use alpha.91.
The eighth package-only example covers Sp(4,2), epsilon/rational
marks, a centralizer over F4 and large-field counts. Ordinary value
localization, term pages and characteristic-two similitude/quotient
selectors remain separate features.

## Finite-image PSp ordinary values

The alpha.91 PSp selector uses the fixed TypeScript source
`3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6`. Exact fixtures preserve
complete ordered metadata in ranks one through three on both odd
residues, with selected rank-four mixed nonuniform values. Tests
compare coefficients, ordered determinant arguments, fixed quadratic
powers, Gauss normalizations, replay IDs, term windows and exact
cyclotomic radical values. These are coefficient comparisons, independent
of the finite-field specializations also recorded in the fixture.

Independent checks use the A4, A5, PSL(2,7) and A6 degree and class-size
lists, rank-two degree/class mass identities, exceptional ordered
quadratic values and the existing nonuniform Sp unipotent evaluator.
Rank-four tests retain a nonzero mixed negative-factor correction
on both residues. Invalid parity, signed return, full orbit, named-input
and scalar-stratum marks are rejected, including for zero expressions.
Immutable replay is scoped to the rank and field residue.

Counts and low-conductor marked values are checked at q = 3¹⁰⁰;
rank-twenty prefix pages require no ordinary value expansion. The
specialization characteristic is at most 2⁵³−1, while extension sizes
are arbitrary precision. The original Sp supplied-class API keeps
its documented q bound; this PSp route uses its shared exact arithmetic
after native field and orbit validation.

Focused source and fresh installed-package tests cover the affected
Sp/GSp/PGSp/PSp entry points. API and parameter-name compatibility use
alpha.90. The seven package-only examples include PSp(2,9). No new
runtime fixture lookup or finite-field coordinate algorithm is used.

## GSp/PGSp specialization cleanup

Alpha.90 retains the alpha.89 public APIs, native IDs, exact fixtures and
formulas. GSp and PGSp now carry one immutable validated snapshot through
representative replay and specialization. Public raw inputs still pass
the same field, full-orbit, name, root and norm checks; PGSp additionally
checks its decorated scalar stratum. Reopened selectors validate the
native IDs and chart before evaluating the stored marks.

Generic argument-tree phase arithmetic moved beside its normalization.
The cyclotomic sum accepts already-paired phases without building an
unused named-orbit table. Native comma-separated class and character
labels share one invariant-culture formatter.

Focused source and fresh installed-package checks cover GSp class and
character catalogs, supplied-class values, selector pages and PGSp
center descent. Existing source fixtures are unchanged. Scope-replay
regressions reject immutable points from another rank or residue branch.
API and parameter-name validation uses alpha.89; all six package-only
examples retain their documented output. The source pins remain
`99d9c70a6a9c1b2b37bf02191a5955286cb2b61e` for existing GSp fixtures
and `30a4cb03a71fdbf96b6f1a8c6aa1644063a0b32e` for PGSp.
No group family or numerical feature is added by this cleanup.

## Adjoint PGSp catalogs and exact descent

The oracle is pinned at `30a4cb03a71fdbf96b6f1a8c6aa1644063a0b32e`.
The same fixture catalogs, symbolic terms and marked values were also
generated at `99d9c70a6a9c1b2b37bf02191a5955286cb2b61e` and agree
exactly, including after the shared Weyl provider updates.

```sh
node eng/oracles/pgsp-selection.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~PGSp'
```

The fixture contains 657 character and 365 class metadata records,
341 selected symbolic pairs, 1,157 term windows and 885 marked values.
Metadata is complete in ranks one through three on both odd residues.
There are 9, 62 and 257 character families and 8, 44 and 130 class
families, respectively. The selected rank-four case has a nonzero
nonuniform negative correction. Marked values are also compared after
transporting every scalar lift correctly.

Tests compare native IDs and ordering, rooted profile normalization,
joint rational-label orbits, exact scalar stabilizers, parity capacities,
center constants/weights, positive degrees, multiplicity coefficients,
formal dependent multiplier phases and exact cyclotomic values.
Fields include 3, 5, 7, 9, 25 and 27, with family counts at 3^100 or
3^101 on the appropriate residue.

Independent checks recover the four PGL(2,q) degree families, q+2
classes, and both involution sizes at q=9. Exact degree-square and class
mass identities hold through rank two. PGSp(4,3) has order 51,840 and
25 classes, matching U4(2).2. A nonuniform rank-four value is −12.
Further tests exercise the solution-label transport when a unitary
start changes by q+1, a scalar point at q=3^100, lazy rank-twenty
prefixes, invalid scalar strata, name/orbit/branch guards, zero values
and complete-expansion budgets with cache recovery.

Alpha.89 source and fresh installed-package checks cover the new PGSp
route and the existing GSp catalogs, values and selectors. API and
parameter-name validation uses alpha.88. The package-only
`examples/PGSpSelection` reproduces the documented PGL(2,9) example.
These are finite checks of arbitrary-rank algorithms; they generate
no full large-rank character table.

Canonical decorated profiles and immutable supplied lifts are covered.
Finite-field coordinates, matrix representative construction and the
ordinary selector for the finite image Sp/{±I} remain separate.
The existing `GreenTable.PSp`/`UnipotentValues.PSp` names continue to
denote the adjoint PGSp convention.

## Common GSp selector and term pages

Build the same pinned TsChevie revision
`99d9c70a6a9c1b2b37bf02191a5955286cb2b61e`. The generator reuses
the supplied-class profiles and compares their exact expressions again
through the public selector before recording class IDs and pages:

```sh
node eng/oracles/gsp-selection.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~GSpSelector'
```

The fixture contains 435 class metadata records, 33 selected pairs,
114 term windows and 42 exact marked values. All class families in
ranks 1–3 are recorded on both odd residues: 8, 44 and 164 families,
respectively. Selected rank-four and rank-five profiles retain nonuniform
corrections. Tests compare exact polynomial coefficients, native
character/class IDs and labels, capacities, full GSp centralizers,
simultaneous rational representatives, trace pairs and mu/rho/free
input ordering.

Field counts include 3, 5, 7, 9, 25, 27, 3^100 and 3^101 as appropriate
to the residue. Total class and character counts agree on every complete
catalog. Independent common-entry regressions check the GL(2,9)
elliptic formula, the coupled determinant/omega relation, ordered
GSp(4,9) extension values and a nonzero nonuniform negative correction
at rank four. A scalar point at 3^100 replays with conductor four.

The lazy-prefix regression opens rank twenty and reads/replays only two
class families. It computes no high-rank character table. Further checks
cover immutable mark snapshots, stale IDs, scope and name mismatches,
wrong roots/norms, nonregular dual marks, zero expressions, backwards
term windows, empty pages and the complete-expansion budget. A failed
preparation leaves the previous selected expression intact; the budget
is part of the cache key.

Alpha.88 uses focused source and installed-package checks for the new
selector and existing GSp catalogs and supplied-class values. Package
validation uses alpha.87 as its API and parameter-name baseline.
`examples/GSpSelection` runs the documented class-replay and term-page
example through the installed package. These finite comparisons preserve
the arbitrary-rank domain without exhaustive table enumeration.

Alpha.89 adds the adjoint PGSp scalar-action classes, center-trivial
character branches and exact descent described above. The ordinary
selector for the finite image Sp/{±I} remains separate.

## GSp ordinary values on supplied classes

Build TsChevie at `99d9c70a6a9c1b2b37bf02191a5955286cb2b61e`
and regenerate its exact supplied-class and public-selector output:

```sh
node eng/oracles/gsp-values.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~GSpValueTests'
```

The fixture has 39 selected expressions, with exact dense coefficient
arrays, native character IDs, rational class names, complete formal
argument trees and fixed scalar/quadratic powers. The generator checks
complete public selector expressions and marked values for the small
default-multiplier cases. Both multiplier branches and q modulo four
residues are represented. Marked points include q = 3, 7, 9, 25 and 27,
opposite root choices, constants ±1 and a reserved multiplier name.

The tests distinguish split norms from unitary alternating Frobenius
products, include torus misses, nonuniform positive and negative symbols,
and a height-two exchanged cuspidal term in rank six. The mixed rank-five
negative correction is nonzero. Clifford-stabilized rows vanish on the
nonsquare coset while retaining all class and character validation.

Independent anchors include the elliptic GL(2,9) value
−theta(x)−theta(x^9), the coupled generator relation, the two nonsquare
degree-30 GSp(4,3) extensions with values ±10, and agreement with the
existing nonuniform Sp row at multiplier one. Another scalar test at
q = 3^100 returns (q−1)i with conductor four, separating extension-size
arithmetic from cyclotomic storage.

The alpha.87 source regression filter covers GSp and the affected
Sp/SO Green matching, ordinary localization, specialization and selector
paths. Package validation compares the public API, including parameter
names, with alpha.86. Installed-package checks cover GSp class/character
catalogs and the new value entry point. The package-only
`examples/GSpValues` runs the README GSp(4,9) example.

These are finite comparisons of arbitrary-rank algorithms. They do not
exhaust high-rank symbols, partitions or conductors. Complete expression
construction is bounded by `maximumTerms`. Alpha.87 exposes complete
supplied-class terms and exact specialization; alpha.88 adds common
class-ID replay and term paging as described above.

## GSp ordinary character catalog

Build TsChevie at `99d9c70a6a9c1b2b37bf02191a5955286cb2b61e`
and regenerate the exact metadata through its public selector:

```sh
node eng/oracles/gsp-characters.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~GSpCharacterTests'
```

There are 648 coefficient/metadata records across the q modulo four
branches 1 and 3. Ranks 1–3 are complete; rank 4 retains every
fixed-only family, nonuniform negative symbols and a deterministic
sample of mixed profiles. The complete family counts in ranks 1–4
are 6, 32, 134 and 516. Tests compare exact degrees, multiplicities,
input moduli, scalar offsets, relation powers, capacities, symbol
marks and native replay IDs. Numeric count checks at 3, 5, 7, 9,
25 and 27 use exact integers.

Independent regressions group the GL(2,q) irreducibles into their
four degree families. Polynomial degree-square sums equal |GSp|
through rank three, and total multiplicities agree with the two
fixed-multiplier class inventories. Metadata retains the multiplier
generator relation powers. Mark validation distinguishes full free
orbits from the fixed quadratic-plane series and rejects stale branch IDs.
Counts and parameter predicates also check q = 3^100.

The alpha.86 focused filter additionally covers the previous GSp
class catalog, Sp reciprocal/Levi/specialization paths and even-SO
character and selector degrees. Package API validation uses alpha.85
as its compatibility baseline. The package-only
`examples/GSpCharacters` reproduces its README output; ordinary
GSp value localization was outside the alpha.86 checkpoint and is
covered by the alpha.87 supplied-class checks above.

## Fixed-multiplier GSp Jordan catalogs

Build TsChevie at `99d9c70a6a9c1b2b37bf02191a5955286cb2b61e`,
set `TSCHEVIE` to that checkout, then regenerate with

```sh
node eng/oracles/gsp-jordan.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~GSpJordanTests'
```

The fixture contains 216 complete ordered profiles in ranks 1–3,
two mixed profiles in rank 8, exact signed trace-pool coefficients
through degree eight and counts in rank 4. Tests compare canonical
names, partitions, return fields, norm targets, formal trace products,
geometric/component marks, joint similitude orbits, multiplicity
coefficients, centralizers and class sizes. Field counts include
3, 5, 7, 9, 25 and 27. The polynomial class equation sums one fixed
multiplier fiber to |Sp|.

Independent checks use the fixed-determinant classification of GL(2,q),
the two relative-sign classes on a pair of regular Sp(2) blocks,
and the trivial base-field action on an exchanged return factor.
The existing GSp unipotent table sizes agree at multiplier one.
An arbitrary-precision count at q = 3^100 and a rank-100 lazy prefix
check counting separately from finite-field realizations.

The focused alpha.85 source/package filter also covers the existing
Sp Jordan, reciprocal, Deligne–Lusztig, specialization, GSp Green
and even-SO selector regressions. The package-only example is
`examples/GSpClasses`. These checks cover the catalog foundation;
Alpha.86 adds ordinary character families, alpha.87 adds supplied-class values,
and alpha.88 integrates native class replay and exact term pages above.

## Reciprocal family catalogs

Build TsChevie at `1782610c2ca606db3adbe961dbdbd76a5e7d2315`
and set `TSCHEVIE` to that checkout. Regenerate the ordered fixtures with

```sh
node eng/oracles/reciprocal-selection.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~Reciprocal'
```

The 1,272 entries cover both sides of Sp and odd SO in ranks one
through three and selected families in rank four. The tests compare
IDs, labels, signed marks, capacity and multiplicity coefficients,
counts at q = 3, 5, 7, 9 and the odd SO centralizers. They check
equality of total row and class counts through rank four and the
class equation through rank three as polynomial identities.
Eight Sp(4) pairs compare symbolic terms, quadratic branches and exact
marked values. Independent checks enumerate the cyclic orbits through
trace degree four at q = 3, 5, 7, recover the class sizes of
SO(3, 3) ≅ S₄ and sum the two Weyl conjugates for Sp(2, 7).

## Type A term pages

Build TsChevie at `1782610c2ca606db3adbe961dbdbd76a5e7d2315` and
set `TSCHEVIE` to that checkout. The generator replays the stored IDs
against the public selector and checks the earlier exact vectors.

```sh
node eng/oracles/type-a-pages.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter 'FullyQualifiedName~TypeAPageTests|FullyQualifiedName~LinearSelectionTests|FullyQualifiedName~DeterminantExpressionTests'
```

Two-term windows cover 22 GL and GU pairs and 42 determinant pairs,
including empty sums, signed arguments and separate Gauss cases. The
51 marked values also exercise direct determinant specialization. The
two five-dimensional examples check all 120 ordered permutations in
each form, with forward and backward seeks. Further checks cover
invalid IDs and windows, the expansion budget, changes of origin and
additive scale, and agreement of central turns and Smith digits with
weight 2⁵³ + 1.

## Determinant character expressions

Build TsChevie at `95dd2601088979c4521cb63c4d5c9a54b5f5b671`.
Set `TSCHEVIE` to that checkout and run

```sh
node eng/oracles/determinant-expressions.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter FullyQualifiedName~DeterminantExpressionTests
```

The 42 expressions compare every coefficient of the degree and
ordered terms, the norm arguments, compressed dual coordinates, central
data and Gauss conditions. At 51 marked points the tests compare the
phase polynomials before evaluating √q and then check the two cyclotomic
coordinates and radicand. Cases include empty sums, both square classes,
q = 9, 25, 27 and 81, a quotient with a fourfold stabilizer and two
constituents, and a cubic projector on a nonlifting class in dimension six.

Independent checks recover the S₄ character table from both PGL(2, 3)
and PGU(2, 3), compare three unitary trace differences with a Hermitian
plane calculation, and vary the torus point on a nonlifting GL₂ class.
A test at 2⁶¹ − 1 keeps the quadratic radical separate from its
cyclotomic coefficient.

## GL and GU family selection

The selector fixtures use TsChevie
`b4758da8c762c2bf8af754dcc20051fb264cf060`. Build a clean checkout of
that revision with `npm ci` and `npm run build`. From the Chevie.Net
root, set `TSCHEVIE` to the checkout directory and run

```sh
node eng/oracles/linear-selection.mjs "$TSCHEVIE"
dotnet test tests/Chevie.Tests -c Release --filter FullyQualifiedName~LinearSelectionTests
```

The public selector supplies both sides of 54 profiles in dimensions
1, 2 and 4. Tests compare the ordered IDs, partitions, input fields,
moduli, capacities, multiplicities, degrees and centralizer orders.
The 22 selected pairs include empty sums, mixed periods and proper
norms. Each term is checked by rational coefficient and ordered phase
argument. Dimension 5 exercises paging, identifier replay and expansion
limits. These are test dimensions. The catalogs generate profiles from n.

## Marked GL and GU character values

With the same checkout as for family selection, run
`node eng/oracles/linear-specialization.mjs "$TSCHEVIE"` and
`dotnet test tests/Chevie.Tests -c Release --filter FullyQualifiedName~LinearSpecializationTests`.
The native TypeScript expressions and the public selector agree on
28 accepted and 13 rejected points. The fixtures record all 58 ordered
coefficients, character phases and contributions, including exact zero
sums and the GL(2) principal series over the field of order 2⁶⁴.

Independent tests use the elliptic orbits in GL(3, 2) and GU(3, 3).
For GU write z = exp(2πi/28), i = z⁷ and P = z⁴ + z⁸ + z¹⁶.
At powers 1, 2, 3 and 8 of a generator the values are iP, P,
−i conjugate(P) and −P. The scalar seventh power gives 32i.
Twisting the row exponent from 1 to 8 multiplies the value at power j
by iʲ and gives 32 on the same scalar.

## Reading symbolic fixtures

The symbolic class and character tests use zero-based case indices. To
inspect one case from the repository root, for example the two signed
torus coordinates of Sp(6) in case 43, run

```sh
node -e 'const s = require("./tests/Chevie.Tests/Fixtures/sp-deligne-lusztig.json")[43]; console.dir(s, {depth: null})'
```

Polynomial arrays list coefficients in ascending powers of q. An empty
array represents zero. A cyclotomic value stores its root of unity order in
`order` and coefficients in ascending powers of the corresponding root
of unity. The entries in `ordered-psu.json` use the same indices as
`ordered-su.json`, so the original and transported column marks can be
compared with the same ordered rows. In the Sp fixtures, `plus` and
`minus` specify the self-dual eigenvalues. The numerical signs on trace
orbits and torus cycles record their respective Frobenius returns.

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

## Rational Jordan classes for GL

`GLJordanClassTests` checks 14 selected inputs in dimensions 1–12 against
TsChevie. It compares the ordered primary components, orbit inequalities,
unnamed types and every coefficient of the centralizer order, class size
and class multiplicity. Cases include different partitions at the same
degree, repeated blocks and distinct orbits with identical partitions.
The tests also compare all single degree-one class sizes in dimension
five with the GL Green table.

To regenerate the fixture from the checkout built above, run

```sh
node eng/oracles/gl-jordan.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gl-jordan.json
```

### Unipotent characters on supplied GL classes

The 17 columns in `gl-unipotent-columns.json` cover selected inputs
from GL(1) through GL(8), including semisimple and mixed classes.
`GLUnipotentColumnTests` checks ordered names, partitions and all 116
polynomials against the pinned ordinary character expansion with trivial
torus character. A separate regression compares all unipotent columns
through dimension six with `UnipotentValues.GL(n)`. A regular elliptic
class in GL(11) checks the alternating hook values beyond the fixture.

```sh
node eng/oracles/gl-unipotent-columns.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gl-unipotent-columns.json
```

### Formal GL Deligne–Lusztig sums

`GLDeligneLusztigTests` compares 22 expressions in dimensions 1–6 with
the pinned TsChevie implementation. It checks the torus cycles, all 62
term polynomials, 132 ordered character arguments and the independently
computed trivial-character values. The cases include mixed classes,
repeated cycles, opposite cycle orientations and empty sums. A separate
check recovers every entry of the GL Green tables through dimension five.
The reference generator works entirely with formal data and symbolic q.

```sh
node eng/oracles/gl-deligne-lusztig.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gl-deligne-lusztig.json
```

### Ordinary GL characters on supplied classes

`GLCharacterExpressionTests` compares 27 expressions in dimensions 1–6
with the pinned TsChevie API. It checks the dual labels, character degrees,
moduli, disjointness conditions, 83 term polynomials and 194 ordered
arguments. Cases cover principal series, cuspidal signs, mixed series,
proper subfield norms and cancellations. For a single degree-one factor,
setting the character to one recovers the corresponding unipotent column
on selected classes through dimension five. No field size is chosen.

```sh
node eng/oracles/gl-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gl-ordinary.json
```

### Ordinary PGL characters by descent

`PGLCharacterExpressionTests` compares 11 symbolic expressions in
dimensions 1–6 with TsChevie, including all 24 coefficients and their
ordered arguments. The tests check 19 accepted and 21 rejected lists
of supplied dual exponents, including a character with an empty value
on the chosen class. Each term's norm powers give the required weights
under common scalar multiplication. Two scalar-related lifts with
phases 1/4 and 3/4 yield the same cuspidal value 2 in PGL(2, 3).

```sh
node eng/oracles/pgl-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/pgl-ordinary.json
```

### Irreducible restrictions to SL

`SLCharacterExpressionTests` compares 17 marked expressions in
dimensions 1–6 with TsChevie, including 37 ordered terms, their exact
coefficients and arguments, character degrees and determinant twists.
The tests cover 24 irreducible restrictions and 11 split restrictions
of index two or three. They reject 13 invalid phase lists, nine invalid
dual rows and the first out-of-range class label in every example.
The implementation uses the ambient GL expression in any positive
dimension, subject to its term limits.

```sh
node eng/oracles/sl-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sl-ordinary.json
```

### Ordered SL constituents

`OrderedSLCharacterTests` compares 64 ordered rows in 25 marked cases
against the pinned TsChevie implementation. Dimensions 2, 3, 4 and 6
cover self-twist orders 2, 3, 4 and 6. The tests compare 142 divisor
components and 182 ordered terms, including compressed partitions,
dual coordinates, Whittaker intervals, rational polynomial weights,
formal Gauss products and exact cyclotomic evaluations. The generator
also checks that summing all h rows recovers the ambient GL value.
For each ordered row the C# tests subtract q^d − 1 from each degree-d
exponent and verify that every contribution and the total stay unchanged.

Changing only the determinant origin in SL(2, 3) exchanges the two
unequal third roots of unity. Other cases cover nonsquare additive
scales over the field of order nine, a zero quartic weight and the
absence of higher traces on indivisible blocks. Invalid permutations,
incomplete stabilizers and class labels are rejected independently
of the surviving weights.

```sh
node eng/oracles/ordered-sl.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/ordered-sl.json
```

### Descent from SL to PSL

`PSLCharacterExpressionTests` checks 15 marked expressions in dimensions
1–6 with 35 ordered terms from TsChevie. The tests compare symbolic
degrees, coefficients and arguments. For 21 accepted rows they check
exact cyclotomic values on all 47 supplied central translates, including
the original representatives, and after a determinant twist. The cases
include center orders 1 through 4, 11 irreducible restrictions with
nontrivial central action and five split restrictions with trivial
central action.

```sh
node eng/oracles/psl-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/psl-ordinary.json
```

### Ordered PSL constituents

The ordered SL generator also checks TsChevie’s PSL expressions against
the same symbolic degrees, Whittaker intervals, compressed coordinates
and terms. The companion fixture `ordered-psl.json` records the center
order and descent decision in the same case order. Of 64 rows, 37 descend
and 27 fail the central character check. The tests compare exact values
and ordered contributions on all 83 accepted lifts, including the original
representatives. A separate PSL(4, 3) test moves the determinant origin
and verifies that the compensating label shift preserves the ordered pair.

```sh
node eng/oracles/ordered-sl.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/ordered-sl.json tests/Chevie.Tests/Fixtures/ordered-psl.json
```

## Rational Jordan classes for GU

`GUJordanClassTests` checks 17 selected inputs in dimensions 1–12 against
TsChevie. The comparisons cover ordered orbit names, normalized partitions,
containing fields, norm targets, signed inequalities, semisimplicity,
canonical type names and every coefficient of the three class polynomials.
Additional checks include both kinds of centralizer factors in one class,
period-two orbit counts at q = 2 and 3, and agreement with all unipotent
class sizes from `GreenTable.GU(5)`. The computation accepts arbitrary
positive dimensions within the limits of the polynomial arithmetic.

```sh
node eng/oracles/gu-jordan.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gu-jordan.json
```

### Unipotent characters on supplied GU classes

`GUUnipotentColumnTests` compares 215 values on 22 supplied classes in
dimensions 1–9 against TsChevie. It checks the ordered row names,
partitions and all polynomial coefficients, including the torus convention
in dimension one, physical cycles in dimension two and a mixed class
with split and unitary factors of the same multiplicity.
The tests also recover every column of `UnipotentValues.GU(n)` through
dimension seven and check the two GU(4) rows from the independent
isotropic-line calculation in TsChevie’s `docs/type-a-character-values.md`.

```sh
node eng/oracles/gu-unipotent-columns.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gu-unipotent-columns.json
```

### Formal GU Deligne–Lusztig expressions

`GUDeligneLusztigTests` compares 39 expressions in dimensions 1–6, 8 and 9
against TsChevie. The fixture records ordered cycles, parameter moduli,
264 polynomial coefficients and 673 ordered character atoms. Cases include
both orders of cycles of lengths two and three, repeated blocks with odd
and even orbit periods, and three tori with no matching points. For each
case the coefficient sum also agrees with the independent decomposition
of R_T(1) from `lusztigInduction` applied to `UnipotentValues.GUOnClass`.

```sh
node eng/oracles/gu-deligne-lusztig.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gu-deligne-lusztig.json
```

### Ordinary GU characters on supplied classes

`GUCharacterExpressionTests` checks 42 expressions in dimensions 1–6, 8
and 9 against TsChevie. The tests compare the dual partitions, period
moduli, distinct-orbit conditions, degrees, 139 ordered terms and 324
signed norm powers. Examples include principal and cuspidal GU(2) rows,
the cuspidal unipotent partition [2, 1] in GU(3), mixed orbit periods
and inverse conjugates inside restricted norms. For one selected class
in each dimension 1–7, the tests recover every unipotent value and degree
by taking a single period-one factor with trivial character.

```sh
node eng/oracles/gu-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/gu-ordinary.json
```

### Ordinary PGU characters by descent

`PGUCharacterExpressionTests` compares 16 expressions in dimensions
1–4 and 6 against TsChevie, with 30 ordered terms. The tests check the
scalar weights of each argument, 28 accepted and 30 rejected exponent
lists, and 18 accepted and 12 rejected lifts. They distinguish signed
dual periods from ordinary Frobenius periods and compare the values
on scalar-related lifts in PGU(2, 3) and PGU(4, 3). Replacing a Jordan
partition by another of equal size can change the scalar order.

```sh
node eng/oracles/pgu-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/pgu-ordinary.json
```

### Irreducible restrictions to SU

`SUCharacterExpressionTests` compares 20 expressions in dimensions
1–4 and 6 with TsChevie. It checks 43 ordered terms, exact degrees,
signed twist polynomials and relative class labels. Of 43 valid dual
exponent lists, 31 give irreducible restrictions and 12 split with
indices 2, 3 or 4. The tests reject all split rows as individual values,
including a zero ambient sum. They also reject 10 invalid dual inputs,
22 invalid class inputs and a label outside each class fibre.
The generator checks that a determinant twist preserves every accepted
value at the supplied phases.

```sh
node eng/oracles/su-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/su-ordinary.json
```

### Ordered SU constituents

`OrderedSUCharacterTests` checks 86 ordered rows for 33 marked inputs
in dimensions 2, 3, 4 and 6 at q = 2, 3, 5, 7 and 9. The fixtures
cover self-twist orders 2, 3, 4 and 6. They compare the symbolic
degrees, 198 divisor components, compressed coordinates and smaller
GU labels. For each of 274 terms the tests compare its polynomial
coefficient, norm arguments, exact character factor, regular scalar
and contribution before checking the individual value.

The tests exchange unequal values by changing the Hermitian origin,
check both additive square classes at q = 9 and distinguish the two
orientations of a signed cubic translation. The domain checks include
an absent higher trace, a wrong stabilizer order, an invalid determinant
and separate term and Gauss budgets.

```sh
node eng/oracles/ordered-su.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/ordered-su.json
```

### Descent from SU to PSU

`PSUCharacterExpressionTests` compares 19 expressions in dimensions
1–4 and 6 with TsChevie. The tests check the ordered norm powers and
polynomial coefficients of 41 terms, including inverse conjugation
inside a norm. For 26 accepted exponent lists they check each exact
cyclotomic character product and the total on all central translates
(61 lifts including the originals) and after a determinant twist.
Fourteen irreducible restrictions fail the SU center condition.
Seven further restrictions have trivial central action but split.
The tests include both rejections on a class with no matching terms.

```sh
node eng/oracles/psu-ordinary.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/psu-ordinary.json
```

### Ordered PSU constituents

The ordered PSU fixture records the center condition and the original
and transported column labels for the 33 ordered SU cases. The generator
checks TsChevie’s PSU degree, terms and compressed coordinates against
the SU expression. Of 86 rows, 40 descend and 46 fail the center check.
`OrderedSUCharacterTests` checks all 124 accepted row and scalar lift
combinations, each with the original and a changed origin. It compares
the exact degree, value and every contribution in order. A mixed
PSU(4, 3) example distinguishes the two column labels when a scalar
exchanges the eigenvalues. Additional checks cover a nontrivial center
on an empty sum, a wrong twist generator and an invalid class label.

```sh
node eng/oracles/ordered-su.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/ordered-su.json tests/Chevie.Tests/Fixtures/ordered-psu.json
```

## Rational Jordan classes for Sp in odd characteristic

`SpJordanClassTests` checks all 8 and 44 symbolic profiles in dimensions
2 and 4, plus ten selected profiles in dimensions 6–16. The inputs reverse
the reference order of the factors, roots and parts. Tests compare the
canonical name, formal eigenvalue order, field and norm degrees, rational
columns, component indices and similitude partners. They check every
coefficient of the orbit capacities, multiplicity, centralizer order and
class size. The two complete catalogs also satisfy the polynomial identity
that the sum of class size times multiplicity equals the group order.

The pinned Sp catalog supplies labels and counts. For the size comparisons
the generator uses the reference centralizer product with both quotient
indices set to one and the order of Sp(2n, q). The fixtures include an
even-degree nonsplit return, repeated trace factors, both self-dual roots
and distinct rational forms of the same partition.

```sh
node eng/oracles/sp-jordan.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sp-jordan.json
```

### Formal Sp Deligne–Lusztig values

`SpDeligneLusztigTests` compares 58 expressions in dimensions 2–16,
including 12 torus misses and 143 terms. The fixtures record the class
name, ordered signed cycles in the defining-weight frame, character
names and moduli, and each ordered argument with its field degree,
Frobenius power and reciprocal choice or its constant root. Tests check
every coefficient in q before and after setting all characters to one.

The cases include distinct `22(11)` and `22(2)` columns, a unitary
return at even trace degree, and a mixed Sp(14) allocation with linear,
unitary and symplectic factors. Separate checks cover the term limit,
repeated eigenvalues, immutable outputs and invalid inputs.

```sh
node eng/oracles/sp-deligne-lusztig.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sp-deligne-lusztig.json
```

### Unipotent character values on Sp Jordan classes

`SpUnipotentColumnTests` checks 629 irreducible values across 27 supplied
profiles of ranks one through six. Each fixture row starts with its
partition or symbol label, followed by the rational coefficients in
ascending powers of q. A label alone denotes a zero value.

The cases include both trace signs, even return degrees, mixed profiles
with both self-dual roots, and a rank-six pair with defect-five almost
character q⁵. On Sp(4) all five signed torus types give equal values for
the two tested component choices, while the cuspidal values differ by q.
Central translation is checked against every rational unipotent column
in ranks one through three.

```sh
node eng/oracles/sp-unipotent-columns.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sp-unipotent-columns.json
```

### Regular toral Sp characters

`SpRegularCharacterTests` compares 58 expressions in ranks one through
eight against TsChevie. Each `index` in `sp-regular-characters.json` selects
the class, word and ordered coordinates in `sp-deligne-lusztig.json`.
Each `point` selects the full atom tuple at that zero-based term index
in the same case. The ordinary API determines the order and signed
coefficient of each of the 143 terms independently of the matching order.

Checks cover the degree polynomials, split and nonsplit signs, mixed
classes and 12 empty sums. The reference accepts 11 sets of marks and
rejects 16. These include short or overlapping reciprocal orbits and an
invalid character on a class missed by the torus. The field sizes serve
only to validate marks. Coefficients are compared symbolically.

```sh
node eng/oracles/sp-regular-characters.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sp-regular-characters.json
```

### Sp characters with GL and GU dual factors

`SpLeviCharacterTests` checks 51 ordered symbolic expressions across
ranks two through six. These include 221 terms and four zero expressions.
The comparisons cover the dual partitions and moduli, canonical class
names, Levi signs, degree polynomials, every coefficient and each
determinant product. The fixtures distinguish reciprocals inside split
norms from negative outer exponents and retain the two rational labels
at ±1. Cases include mixed GL and GU factors and unitary returns of even
degree. The reference accepts seven sets of marks and rejects eleven.

All 58 regular cases also run through the Levi constructor with
multiplicity one. The tests compare signs, degrees, ordered arguments
and every coefficient. An Sp(8) example checks that reversing either
the class phases or the dual exponents fails on that specific argument.
The expansion tests cover the combined cycle choices, including the
residual row, the points per choice and the distinct determinant tuples
before cancellation.

For uniform residual rows the same suite checks 45 more expressions
through ambient rank seven, including 149 terms and ten zero expressions.
The reference accepts eight sets of marks and rejects twelve. The tests
compare mixed classes, both rank-one row origins, signs, degrees and
ordered determinant products. The catalog fixture checks all 91 rows
in ranks one through five. The general selector accepts every row.
The uniform selector accepts 19 singleton rows and rejects the other 72.

For nonuniform residual rows the tests compare 71 expressions with
208 terms, eleven zero expressions and 16 accepted and 16 rejected
sets of marks. Paired Sp(6) cases fix the uniform contribution while
the rational component at −1 reverses the q/2 correction. The largest
residual rank tested is six, including the defect-five symbol in Sp(14).
The rank bounds apply only to the fixtures. With no named factors,
the ordinary route reproduces all 629 values in the 27 reference
columns of `sp-unipotent-columns.json`.

```sh
node eng/oracles/sp-levi-characters.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/{sp-levi-characters,sp-residual-domain,sp-uniform-residual,sp-nonuniform-residual}.json
```

## Ordered Sp characters with orthogonal factors

The generator calls `symplecticInvolutionSeriesExpression` on 93 labeled
uniform cases with dual −1 ranks one through five. It checks six invalid inputs.
Both residues modulo four give 382 terms in total, 158 with fixed
quadratic powers and 274 with nonzero Gauss coefficients. Tests compare
the exact coefficients in the basis 1, i at each power of √q, ordered
determinant arguments, quadratic powers, degrees and core central signs.

The cases include both Witt forms, equal rows, shifts, mixed GL and GU
factors and a positive residual rank. On a mixed Sp(4) class, transposing
the symbol reverses the Gauss term. Exchanging the rational component
at +1 as well restores the value in both branches.

The same generator records 91 nonuniform cases in dual −1 ranks four,
five and nine. Both branches together have 390 terms, 132 with fixed
quadratic powers and 252 with nonzero Gauss coefficients. The tests
project all 16 orders in a four-single family onto the columns of
signed half-defect ±2. On the two mixed Sp(8) classes these projections
recover opposite nonzero corrections of magnitude q³. Cases in Sp(18)
exercise both placements of heights two and three.

The combined-symbol fixture adds 105 cases with nonuniform positive
rows of ranks two, three and six. Its 492 terms include 110 with fixed
quadratic powers and 410 with nonzero Gauss coefficients. In Sp(14),
summing the coefficient of eta(x1) over the eight rational components
of (6,4,2) with the product of the first and last component signs
isolates the column pair (a,b) = (1,2). The two branches give q⁷ and
−q⁷, with zero Gauss coefficient. Both transforms are needed for this
height-three local trace.

```sh
node eng/oracles/sp-involution-series.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/{sp-involution-series,sp-nonuniform-orthogonal,sp-combined-symbols}.json
```

## Exact ordinary Sp values on marked classes

The specialization generator takes only labels and marks from the
symbolic fixtures. It computes fresh values with the pinned TsChevie
ordinary and involution series APIs. The 80 expressions have 110 valid
mark sets and 57 rejected ones. Tests compare exact degrees, values and
235 ordered contributions for regular and Levi expressions. Ordered
rows include 36 values with nonzero radical coefficients.

The extension fields of sizes 9, 25 and 27 test extraction of square
factors and the sign of the imaginary Gauss root. The Sp(14) mixed
classes use nonuniform rows on both sides. The checks also include
reciprocals inside split norms, unitary returns and invalid marks on
torus misses.

```sh
node eng/oracles/sp-specializations.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sp-specializations.json
```

## Odd-dimensional SO coefficient parity in odd characteristic

`OddOrthogonalGreenTests` compares all 6,914 Green entries and 146 class
sizes in odd dimensions 3 through 13. It checks ordered labels, cycle
parameters, partitions and component indices, as well as the total
unipotent count q^(2n²) for rank n. SO(3) uses the rank-one type A
labels. SO(5) checks both class sizes for (3,1,1). SO(9) checks the
four signs of the cuspidal Green row on (5,3,1).

`OddOrthogonalUnipotentTests` compares all 8,447 character values in
the same dimensions, including the ordered symbols and rank-one
partitions. The two tables share their class fixture after the generator
checks all columns and sizes. SO(9) tests that the additional Green
row on (5,3,1) contributes zero to the restrictions. SO(13) checks
the quarter coefficients of the defect-five cuspidal degree.

The generator calls TsChevie on the split `so` datum. In odd dimension
SO has trivial center, so the Chevie.jl `pso` cases provide independent
checks in dimensions 5, 7, 9, 11 and 13. These include symbolic coefficients
and evaluations at q = 3, 5, 27 and 49 (125 in place of 49 for SO(13)).
With the pinned checkout built as above, regenerate both fixtures using

```sh
node eng/oracles/so-green.mjs ../ts-green
git diff --exit-code -- 'tests/Chevie.Tests/Fixtures/so-odd-*.json'
```

## Odd-dimensional Spin coefficient parity in odd characteristic

`SpinGreenTests` compares 26,288 Green polynomials in v = √q and 302
class sizes in q across ranks 1–7. Each comparison includes the ordered
row and column labels, partitions, signed cycle parameters and component
indices. The sizes sum to q^(2n²) in each rank. Spin(9) checks the five
component classes above (5,3,1). Spin(15) checks the additional faithful
cuspidal series with values ±2v¹³ on the two central lifts of (9,5,1).

`SpinUnipotentTests` compares 29,088 character polynomials in q across
the same ranks. It checks symbol order, the two rank-one characters and
the 302 shared class sizes. The Spin(5) cuspidal character agrees on the
two lifts of (2,2,1) where a faithful Green row changes sign. Spin(9)
checks every character on the five classes above (5,3,1) against SO(9).

The generator uses the public TsChevie `spin` datum and checks the
Chevie.jl coefficients for ranks 2–7, including the characteristic 3
and 5 cases in dimensions 7 and 9 respectively. It also checks every
character row against SO using the class fusion in the reference.
Regenerate both fixtures with

```sh
node eng/oracles/spin-odd-green.mjs ../ts-green
git diff --exit-code -- 'tests/Chevie.Tests/Fixtures/spin-odd-*.json'
```

## Odd-dimensional SO coefficient parity in characteristic two

`OddOrthogonalGreenCharacteristicTwoTests` compares all 10,321 entries
and 177 class sizes in odd dimensions 3 through 13. It checks the ordered
type B signed cycles, rank-one partitions, rational classes and epsilon
marks on the symplectic quotient. The SO(5) checks distinguish the two
geometric classes of type (2,2) and the opposite cuspidal Green values
on the two rational forms of the regular class.

`OddOrthogonalUnipotentCharacteristicTwoTests` checks all 10,321 character
polynomials, the ordered symbols, the marked class partitions and the
177 class sizes in the same ranks. In SO(5), the cuspidal character has
values q/2 and (q − q²)/2 on `22` and `(22)`, and opposite values q/2 and
−q/2 on the two regular classes.

Before writing the two fixtures, the generator compares the pinned
TsChevie `so` and `sp` tables at each rank. Only the input dimension
and the type B or C Green row prefix differ. It also compares the SO tables
in dimensions 3, 5, 7 and 9 with Chevie.jl symbolically and at q = 2, 4
and 8. To repeat the comparisons, run

```sh
node eng/oracles/sp-green.mjs ../ts-green
git diff --exit-code -- tests/Chevie.Tests/Fixtures/sp-{green,unipotent}-p2.json
```

## Split even-dimensional SO coefficient parity in odd characteristic

`EvenOrthogonalGreenTests` compares all 4,431 polynomial entries and
115 rational class sizes in dimensions 4, 6, 8, 10 and 12. It checks
both axes, including split Weyl indices, geometric and component class
indices, the A₁ × A₁ and A₃ conventions, and the total q^(2n(n−1)).
Separate tests fix the signs on very-even classes for ranks four and six.
The Chevie.jl comparison uses the split SO cases in dimensions 8, 10
and 12 and converts even powers of √q to powers of q.

`EvenOrthogonalUnipotentTests` compares 3,261 character polynomials
in the same dimensions. It checks the ordered symbol rows, constituent
indices, rational classes and sizes, including the different orientations
of the degenerate pairs for SO⁺(8) and SO⁺(12). The generator verifies
the shared column data before storing it in the Green fixture.

Regenerate both fixtures from the same built TsChevie checkout.

```sh
node eng/oracles/so-plus-green.mjs ../ts-green
git diff --exit-code -- 'tests/Chevie.Tests/Fixtures/so-plus-*.json'
```

## Split even-dimensional SO tables in characteristic two

`EvenOrthogonalGreenCharacteristicTwoTests` compares all 2,401 Green
polynomials and 85 rational class sizes in dimensions 4, 6, 8, 10 and 12.
The tests check the ordered axes, split Weyl indices, epsilon marks,
geometric and component class indices and the total q^(2n(n−1)).
They cover the A₁ × A₁ and A₃ conventions, the first nonprincipal
series at rank four and the orientation of the split pairs at ranks
four and six.

`EvenOrthogonalUnipotentCharacteristicTwoTests` checks all 2,401 character
polynomials in the same dimensions against the ordered symbols and the
85 shared rational classes and sizes. It checks the constituent order at
ranks four and six and the opposite cuspidal values on `62(11)` and `62(2)`.

The generator checks the TsChevie tables against the Chevie.jl split SO
cases in dimensions 8 and 10 symbolically and at q = 2, 4 and 8.
Regenerate both fixtures from the pinned checkout with

```sh
node eng/oracles/so-plus-green-p2.mjs ../ts-green
git diff --exit-code -- 'tests/Chevie.Tests/Fixtures/so-plus-*-p2.json'
```

## Nonsplit even-dimensional SO coefficient parity

`NonsplitOrthogonalGreenTests` compares 3,639 exact polynomials and
103 rational class sizes in dimensions 4, 6, 8, 10 and 12. It verifies
the ordered labels, geometric and component indices, the exchanged
A₁ factors, the unitary A₃ order and the total q^(2n(n−1)).
Ranks four through six also check the odd signed cycle condition and
the rational flag count. The generator compares all entries and sizes
in these three ranks with the Chevie.jl SO⁻ reference.

`NonsplitOrthogonalUnipotentTests` compares 2,577 exact character
polynomials and the shared class axis in the same five dimensions.
A separate SO⁻(18) check uses selected coefficients and values of the
defect-six cuspidal character `(0,1,2,3,4,5|)`. Its family is the first
with a nonsymmetric Fourier matrix.

Regenerate both fixtures from the same built TsChevie checkout.

```sh
node eng/oracles/so-minus-green.mjs ../ts-green
git diff --exit-code -- 'tests/Chevie.Tests/Fixtures/so-minus-*.json'
```

## Symplectic coefficient parity

`SymplecticGreenTests` checks all 17,603 generalized Green entries and
231 rational class sizes for Sp(2) through Sp(12) in odd characteristic.
Each sparse term pairs a nonnegative exponent with a rational coefficient
string. Green exponents count powers of v = √q and class-size exponents
count powers of q. Checks include the rank-one labels, all signed cycle
types in higher ranks, both class indices, Jordan partitions and the
class-size sum q^(2n²) for Sp(2n).

`SymplecticUnipotentTests` compares all 13,478 character values for
the same six dimensions. The character fixture records sparse terms
in q, row names, normalized symbols and the Sp(2) character partitions.
The generator verifies equality of both sets of rational columns before
storing their labels, class indices, Jordan partitions and sizes once in
the Green fixture. The Sp(4) cuspidal row checks signed half coefficients
on the two forms of (2,1,1), where a nonprincipal Green row has opposite
half powers of q. Sp(12) includes the first defect-five symbol.

`SymplecticGreenCharacteristicTwoTests` checks 10,321 Green entries and
177 class sizes through Sp(12) in characteristic two. The tests compare
ordered rows, rational class indices, Jordan partitions and epsilon-zero
markings. All sparse terms use powers of q. Sp(4) distinguishes the two
geometric classes of type (2,2) and checks the opposite regular values
of the cuspidal row. The generator compares the five compatible Chevie.jl
Sp cases (dimensions 2, 4, 6, 8 and 12) symbolically and at q = 2, 4 and 8.

The same Green tests check 10,321 entries and 177 class sizes through
GSp(12) in characteristic two. Before writing `sp-green-p2.json`, the
generator computes both the `sp` and `csp` tables and requires exact
agreement of all coefficients, ordered labels, parameters, rational
class indices and epsilon markings. It also compares GSp in dimensions
2, 4, 6 and 8 against Chevie.jl symbolically and at q = 2, 4 and 8.
GSp(4) retains both regular forms with opposite cuspidal Green values.

For the adjoint datum the generator compares all 10,321 Green entries
and 177 class sizes through rank 6 with the ordered Sp fixture, including
the signed cycles, class indices and epsilon markings. It also checks
the Chevie.jl `psp` Green tables in dimensions 2, 4, 6 and 12 symbolically
and at q = 2, 4 and 8. In PGSp(4, 4) the two regular classes each have
size 30,600 and the cuspidal Green row takes values 4 and −4.

In characteristic two `SymplecticUnipotentTests` checks 10,321 character
values and 177 rational class sizes for each of Sp, GSp and PGSp through
dimension 12. The generator requires exact equality of the ordered
symbols, labels, partitions, epsilon markings and coefficients before
sharing the fixtures. All three groups have cuspidal values ±q/2 on the two
regular forms in dimension four. The defect-five row in dimension 12
has values ±q⁵/4 on forms of type (8,4). The generator also checks the
five Sp, four GSp and four PGSp character tables from Chevie.jl
symbolically and at q = 2, 4 and 8. The adjoint cases cover dimensions
2, 4, 6 and 12.

`GSpGreenTests` checks all 6,181 Green entries and 139 class sizes for
GSp(2) through GSp(12) in odd characteristic, including ordered labels,
parameters and component indices. GSp(4) tests fusion of regular classes.
GSp(12) checks the signs of the cuspidal row on the four rational forms
of (6,4,2).

For the adjoint PSp datum, `GSpGreenTests` checks the same 6,181 entries
and 139 class sizes. The generator compares the ordered `psp` and `csp`
tables in each even dimension from 2 through 12. It checks relative
ranks, central characters and local system counts against the Sp series
with trivial central character. The four Chevie.jl `psp` cases in
dimensions 4, 6, 8 and 12 supply independent symbolic and numerical
checks at q = 3, 5, 9, 25, 27 and 125. The rank-one test checks the
regular class fusion in the full adjoint group.

`SymplecticUnipotentTests` compares all 7,986 character values through
rank 6 for each of GSp and PGSp, with ordered symbols, rank-one
partitions and the rational classes and sizes from the GSp Green fixture.
The GSp(4) test checks every character on both pairs of fused classes.
The PGSp(4, 3) test checks the entire cuspidal row and the size of
class 211. The generator requires identical
ordered Green and character tables for the `csp` and `psp` data before
sharing fixtures. It compares both groups against Chevie.jl in dimensions
4, 6, 8 and 12 symbolically and at q = 3, 5, 9, 25, 27 and 125.

With the pinned checkout built as above, regenerate the symplectic data using

```sh
node eng/oracles/sp-green.mjs ../ts-green
git diff --exit-code -- 'tests/Chevie.Tests/Fixtures/sp-*.json' 'tests/Chevie.Tests/Fixtures/gsp-*.json'
```

For Sp in odd characteristic the generator calls `greenTable` with `squareRoots: true` on the split
symplectic datum in characteristic 3 and calls `unipotentValues` on the
same class data. It checks both tables against all seven compatible
Chevie.jl fixture cases for dimensions 4, 6, 8 and 12, including the
characteristic 5 check in dimension 4. The generator also compares the
33 character table specializations at field sizes 3, 5, 9, 25, 27 and 125.

## External exact parity

`examples/CoxeterParity` compares the installed package with external
`rootdata-v1` results for 23 finite groups (A0–A5, B1–B4, C1–C4,
D2–D5, E6/E7/E8, F4 and G2). The 5,068 exact checks cover Cartan matrices,
root coordinates, reflection degrees, orders and generator actions.
A negative control changes an A1 Cartan entry and requires the comparison
to fail. Coordinates identify roots across ordering conventions.

The reference used Julia 1.11.7 and Chevie.jl revision
`00aacd4d90da277a3ea1567802c254d94c052cc9`.
The source NDJSON SHA-256 is
`cee0a8d23081d53dded175cfe5661a5b39efc9f15a271fe7959507b0e5567a94`.

To repeat the comparison with an existing reference file, first run
package verification and then run

```sh
dotnet run --project examples/CoxeterParity -c Release \
  -p:RestoreAdditionalProjectSources="$PWD/artifacts" \
  -p:RestorePackagesPath="$PWD/artifacts/parity-packages" \
  -- --rootdata /path/to/rootdata-v1.ndjson
```

The separate `eng/oracles/coxeter-foundations.jl` driver emits exact words,
lengths, element orders, longest elements and small-group Bruhat matrices.
The consumer accepts `--foundations /path/to/coxeter-foundations.ndjson`.
The Julia element and Bruhat comparisons remain unverified. Generated
outputs stay outside the repository or under the ignored `artifacts/` directory.

The previous GAP3 check used revision
`64365f30757f5374c86511b377d7d98eb15c1e02` and all powers E(n)^k for
-n ≤ k ≤ n, n = 1, 2, 3, 4, 5, 6, 7, 8, 10, 12. Its independent driver is
`eng/check-chevie.py`, and `examples/ParityProbe` emits the installed-package
values. No GAP3 fixture collection is redistributed.
