# Sources and licenses

The existing MIT license and Elad Zelingher copyright are preserved unchanged.
The arithmetic and Coxeter foundations were written from mathematical
definitions. The classical group implementations and test data
use the following additional sources.

## Spin vector restrictions at odd q

The vector restriction and phase conventions follow MIT
[TsChevie f8c346a](https://github.com/darkl/TsChevie/tree/f8c346a041444ea5b225691394159fd2fdf32876/src/unipotent/class-functions).
In `irreducible`, `ordinary-return/ReturnPoint.ts` and
`spin-packets/PacketShape.ts` give the connected Cayley columns.
`spin-catalog/rows/ImageValues.ts` and `assembly/VectorSpinCharacter.ts`
give the SO restrictions. The affine substitution uses
`spin-exchange/ExchangeOrdinary.ts`, `spin-expressions/SpinPhases.ts`,
`spin-packets/PacketTerms.ts` and `selection/spin/Phases.ts`.
`eng/oracles/spin-vector-values.mjs` records the source contributions
and the public selector results at the same ordered marks.

## Spin character spectra and descent at odd q

The ordered spectra, affine exponent charts and descent tests follow MIT
[TsChevie 4f39462](https://github.com/darkl/TsChevie/tree/4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7/src/unipotent/class-functions).
In `irreducible/spin-catalog/rows`, `Spectra.ts`, `Selector.ts` and
`Selection.ts` specify the fixed symbols, component and twist divisors,
quarter-turn congruences and coordinate refinements.
`irreducible/spin-exchange/ExchangeSpectrum.ts` gives the joined return
weights. The volume and diagonal actions use `SpinConditions.ts`,
`SpinOrbits.ts` and `ReturnAction.ts` in `irreducible/spin-central`.
The ordinary replay order and labels follow `selection/spin/Catalog.ts`.

`eng/oracles/spin-characters.mjs` records ordered symbolic pages and
marked tuples. The rank-seven, mixed-return, kernel and repeated-pool
checks adapt `test/spin-character-catalog.test.ts`, including its
CTblLib 1.3.11 central sectors for Spin₈⁺(3).

## Spin central fusion and finite images at odd q

These class algorithms follow MIT
[TsChevie 4f39462](https://github.com/darkl/TsChevie/tree/4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7/src/unipotent/class-functions).
In `irreducible/spin-central`, `SpinCentre.ts` fixes the lattice
and volume indices. `SpinClassTransport.ts` and `SpinClassFusion.ts`
give the signed matching guards, two-frame action and quotient
stabilizers. The reduced half powers use the conventions of
`irreducible/spin-expressions/SpinPhases.ts`. Family order and
labels follow `irreducible/spin-catalog/classes/SpinClassCatalog.ts`
and `selection/spin/Catalog.ts`.

`eng/oracles/spin-fusion.mjs` adapts marked cases from
`test/spin-class-fusion.test.ts` and records symbolic results and
selector IDs. The six- and eight-dimensional centralizer checks
use its CTblLib 1.3.11 references for 4.U4(3) and O8+(3).

## Spin vector projections and lift fibers at odd q

The signed projection and lift conventions follow MIT
[TsChevie 4c958b1](https://github.com/darkl/TsChevie/tree/4c958b14cd759aeb6cb729f856951ec0b33d3b76/src/unipotent/class-functions/irreducible).
`spin-catalog/classes/ClassLabels.ts` orders the fixed and free
primaries and compares opposite proper frames. `signed/OrdinaryFlags.ts`
and `signed/SignedSpinDomain.ts` specify the Cayley signs, quadratic
marks, phase checks and support tests. The stabilizer and ordered
cosets follow `spin-central/SpinClassFibre.ts`. The SO centralizer
uses the fixed and free factors in `spin-central/SpinClassFusion.ts`.

`eng/oracles/spin-projections.mjs` records the ordered labels,
multiplicities, centralizer polynomials, signed representatives and
lift indices. The C# projection IDs identify these profiles before
any central fusion between different vector classes.

## Spin and GSpin orbit profiles at odd q

The four-element orbit catalogs follow MIT
[TsChevie 4c958b1](https://github.com/darkl/TsChevie/tree/4c958b14cd759aeb6cb729f856951ec0b33d3b76/src/unipotent/class-functions).
`irreducible/spin-catalog/DualOrbits.ts` specifies the partition order,
signed returns, Möbius counts and quadratic refinements.
`OrbitStarts.ts`, `CatalogDomain.ts`, `irreducible/paired/PairedSpectrum.ts`
and `irreducible/signed/SignedSpinDomain.ts` give the field checks and
canonical turns. The return labels and ordered slots follow
`selection/spin/Catalog.ts`.

`eng/oracles/spin-orbits.mjs` records exact polynomial coefficients,
ordered profiles and marked tuples from those modules. The C# orbit
IDs identify profiles before the group-specific selection step.

## Odd-dimensional isometries and finite projective images at odd q

The signed O selector and the PO-image and PSO-image selectors follow
MIT [TsChevie 952529d](https://github.com/darkl/TsChevie/tree/952529d6ad27e3e27cf618d2855dde93cb8e0867/src/unipotent/class-functions).
`selection/orthogonal/OddDimension.ts` supplies the sign order, labels,
multiplicities and centralizer factors over the SO families from
`selection/Reciprocal.ts`. The fixed scalar powers and their exact
specialization follow
`irreducible/orthogonal-variants/OrthogonalVariantExpression.ts`.

`eng/oracles/o-odd.mjs` records the public selector's native IDs,
symbolic terms and exact marked values. It checks the ordered phases
against the corresponding SO or signed O expression. The independent
O(3,3) checks use the permutation characters of S₄ and the direct
factor {±I}.

## Finite image of even O in odd characteristic

The selector for O±(2n,q)/{±I} follows MIT
[TsChevie c2b5e07](https://github.com/darkl/TsChevie/tree/c2b5e0797f0fb11f37b659d092ad4627fbb89b21/src/unipotent/class-functions).
`selection/orthogonal/{Frame,Isometries,Characters,Values}.ts` defines
the PO-image labels, discriminants and scalar action. The orbit counts
use `catalogs/projective/ProjectiveTraceCounts.ts`. The parity conditions
and O lift use `selection/ReciprocalDescent.ts` and
`irreducible/gso/projective/{ProjectiveOrthogonalDescent,ProjectiveOrthogonalVariants}.ts`.

`eng/oracles/po-image.mjs` records exact public selector output.
The shared isometry fixture generator binds each covering character by
its symbols, free slots, constituent, frame and Clifford choice. It
checks the opposite scalar lift by exchanging the marked fixed spaces
and translating the free turns. Independent tests take the scalar
quotient of the four-dimensional reflection groups over F₃.

## Even-dimensional full isometry values in odd characteristic

The O±(2n,q) ordinary value selector follows MIT
[TsChevie 892791d](https://github.com/darkl/TsChevie/tree/892791ded7757462ca32fa365c5282be3c69c1a5/src/unipotent/class-functions).
`selection/orthogonal/Values.ts` resolves the field residue after
`irreducible/orthogonal-variants/FullOrthogonalExpression.ts` and
`OrthogonalSimilitudeSource.ts` combine the ordered SO sources.
The reversing component follows the marked Waldspurger extension
in `irreducible/full-orthogonal/{OuterExpression,OddFieldTraces}.ts`
and the ordered symbol expansion in
`irreducible/orthogonal/OrthogonalPairedExpansion.ts`.
GO at square multiplier shares the normalized odd-space trace
and adds its own scalar and multiplier phases.

`eng/oracles/o-even-values.mjs` records the public O selector's
expressions, term windows and specializations. It also reads the
individual signed coefficients and cyclotomic phases from the
native isometry sum. All recorded values are test inputs.

## Even-dimensional full isometry characters in odd characteristic

The O±(2n,q) character catalog follows MIT
[TsChevie 892791d](https://github.com/darkl/TsChevie/tree/892791ded7757462ca32fa365c5282be3c69c1a5/src/unipotent/class-functions).
`selection/orthogonal/{Frame,Characters}.ts` gives the native SO
orbit order, labels and extension choices. The graph stabilizer and
the opposite frame of an induced pair follow
`irreducible/full-orthogonal/OuterExpression.ts` and
`irreducible/orthogonal-variants/OrthogonalSimilitudeSource.ts`.
The C# selector uses the existing SO fixed symbols, reciprocal
orbit supplies and Jordan degree computation.

`eng/oracles/o-even-characters.mjs` records both public selectors
and matches SO rows by their complete dual labels. It checks
extension choices and records the coordinate conditions and
exponent tests from `irreducible/orthogonal/OrthogonalCharacterDomain.ts`
and `irreducible/even-symplectic/EvenCharacterSpecialization.ts`.
The independent degree tests use the class algebra of the two
reflection groups in dimension four over F₃.

## Even-dimensional full isometry classes in odd characteristic

The O±(2n,q) catalog follows MIT
[TsChevie 74606d6](https://github.com/darkl/TsChevie/tree/74606d63e64ec9fba7da38d7e88b0ff3bd4156cd/src/unipotent/class-functions).
`selection/orthogonal/{Frame,Isometries,Columns}.ts` supplies the
component order, isometry fusion, discriminant transport and native
labels. The ordered fixed spaces and centralizer factors follow
`catalogs/orthogonal/OrthogonalJordanData.ts`. The catalog reuses
the even SO classes and signed reciprocal trace supplies.

`eng/oracles/o-even-classes.mjs` records the public O selector output.
It obtains the full isometry order by dividing the GO order by q−1
and uses exact polynomial division for class sizes. A separate
four-space test constructs reflections over F₃ directly from the
two quadratic forms and computes conjugacy orbits on the generated
groups.

## Finite image of even SO in odd characteristic

The selector for SO±(2n,q)/{±I} follows MIT
[TsChevie 757b97a](https://github.com/darkl/TsChevie/tree/757b97acffbc8475539b0c9904ef0e317461a08c/src/unipotent/class-functions).
The proper frames, negation action, parity order and selected SO traces
use `selection/orthogonal/{Frame,Isometries,Characters,Values}.ts`,
`selection/ReciprocalDescent.ts` and the scalar weight in
`irreducible/gso/projective/ProjectiveOrthogonalDescent.ts`.
`eng/oracles/pso-image.mjs` records exact selector output and compares
both SO lifts by their signed primaries, fixed spaces and proper frame.
The four-space regressions use the equal-sign subgroup in the split
model below and PSL₂(9) ≅ A₆ in the nonsplit case.

## Rational adjoint PSO in even dimension

The proper scalar quotient follows MIT
[TsChevie 757b97a](https://github.com/darkl/TsChevie/tree/757b97acffbc8475539b0c9904ef0e317461a08c/src/unipotent/class-functions).
The class and character selectors use
`selection/orthogonal/{Frame,Similitudes,Isometries,Characters,Values}.ts`
and `irreducible/gso/projective/{ProjectiveOrthogonalDescent,ProjectiveOrthogonalExpression}.ts`.
The GSO orientations and multiplier character relations remain those
of the proper vector frame. `eng/oracles/pgo-selection.mjs --proper`
uses the pinned public PSO and GSO selectors to record ordered family
metadata, lift correspondence, symbolic values and exact scalar transports.

The independent split four-space regression uses the action on the
two rulings of the determinant quadric, with transposition interchanging
the rulings. See the [split orthogonal model](https://www.numdam.org/item/10.5802/jep.106.pdf#page=30)
and the [GAP Character Table Library entry for S₄](https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/ctbltoc/data/s4.html).
The tests form tensor products and wreath product characters from
the five S₄ rows. They bind the two factors to signed eigenvalue
starts, proper orientations, dual symbols and both Clifford choices.

## Full rational PGO in even dimension

The odd-field class and character catalogs follow MIT
[TsChevie 0aff9a3](https://github.com/darkl/TsChevie/tree/0aff9a341c1a38decd51762a39ba7b89f8077a5a/src/unipotent/class-functions).
The primary sources are `catalogs/orthogonal/GOClassRecords.ts`,
`selection/orthogonal/{Characters,Similitudes,Values}.ts`,
`selection/ReciprocalDescent.ts` and
`irreducible/gso/projective/{ProjectiveOrthogonalDescent,PGOCharacterExpression}.ts`.
The projective selector reuses GO lift profiles, rational marks and
ordinary traces. The reciprocal parity pools and dependent exponent
calculation are shared with PGSp.

`eng/oracles/pgo-selection.mjs` records the native row and column
order, projection to GO IDs, polynomial metadata, exact argument trees,
multiplier equations and marked values under rational scalar transport.
The test generator reads the pinned source via its public selector and
class catalog. The four-dimensional independent checks use the
PGL₂(q) wreath product in split type and PGL₂(q²) extended by the
field involution in nonsplit type. The orthogonal and MIT attribution
below also applies to the underlying GO calculations.

## Even-dimensional GO ordinary values

The value localization uses MIT
[TsChevie 63ea83a](https://github.com/darkl/TsChevie/tree/63ea83a9ef4ee32df34d10d5e8aa252e7d74962f/src/unipotent/class-functions).
The principal sources are
`irreducible/gso/full/{GOCharacterExpression,GOInducedExpression,GOOuterOrdinary,GOOuterUnipotent}.ts`,
`irreducible/full-orthogonal/OddFieldTraces.ts` and the shared
signed-block allocation and orthogonal Fourier routines. Connected
values reuse the existing GSO implementation before resolving the
field residue. Improper values retain both extension choices, ordered
fixed symbols, native fork constituents, local Green traces and
unreduced multiplier relations.

`eng/oracles/go-values.mjs` records 4,286 selected pairs and 16,722
marked inputs in ranks 2–6. It compares polynomial coefficients,
formal argument trees, fixed powers, exact cyclotomic values and
native term windows. Existing source fixtures remain unchanged.
The return-field averages use the shared C# signed-block traversal,
exact arithmetic and Green providers, with no runtime oracle data.

Independent checks use tensor interchange and Frobenius descent
of GL2 Steinberg characters, determinant/multiplier quotient
characters, and maximal-isotropic-plane induction in SO5 over q².
The Steinberg normalization agrees with
[Digne–Michel, Proposition 2.13](https://msp.org/pjm/2015/279-1/pjm-v279-n1-p10-p.pdf#page=11).
The existing orthogonal scholarly and MIT attribution is retained.

## Even-dimensional GO ordinary character catalogs

The Clifford catalogs use MIT
[TsChevie 63ea83a](https://github.com/darkl/TsChevie/tree/63ea83a9ef4ee32df34d10d5e8aa252e7d74962f/src/unipotent/class-functions).
The relevant algorithms are unchanged from 8848596:
`selection/orthogonal/Characters.ts`,
`irreducible/gso/{GSOCharacterData.ts,full/GOCharacterParameters.ts}`
and the common connected coordinate validator. Invariant connected
rows have two determinant extensions; orientation and multiplier graph
pairs induce to one GO row per orbit.

C# reuses the complete GSO family stream, exact degrees, orbit
capacities and unreduced coordinate validation. Structural graph
pairing retains native order without matching labels heuristically.
GO restrictions retain both GSO rows and all SO multiplicities;
a multiplier graph pair has equal SO restrictions despite distinct
connected lifts. The existing GO class catalog supplies class IDs
and all four multiplier/determinant charts.

`eng/oracles/go-characters.mjs` records 10,568 exact ordered families
and 45,900 validated original mark sets in dimensions 4–10, both Witt
forms and both odd residues. Common formal mark generation is shared
with the GSO oracle without changing its pinned fixtures. Independent
inventories use GL2 character labels, common-scalar quotient conditions,
inverse-transpose swap on the split tensor model, and q-Frobenius
on the nonsplit Hermitian GL2(q²)/U1 model. No runtime oracle data,
field-coordinate recovery or logarithm routines are introduced.
Existing orthogonal scholarly and MIT attribution remains applicable.

## Even-dimensional GO class catalogs

The full GO catalogs use MIT
[TsChevie 8848596](https://github.com/darkl/TsChevie/tree/8848596b37af839c6717847dd3969cdbbea87f59/src/unipotent/class-functions).
The relevant algorithms are unchanged from 481a276:
`catalogs/orthogonal/GOClass{Catalog,Marks,Records}.ts`,
`selection/orthogonal/{Similitudes,Columns}.ts` and
`irreducible/gso/full/GOClassParameters.ts`.
They provide the proper and determinant-reversing charts, simultaneous
diagonal action, canonical root exchange, quadratic returns and full
centralizer orders.

C# shares one profile, centralizer, connected-tuple and marked-root
implementation with GSO. Typed marks distinguish two even spaces,
two odd spaces and the even/odd quadratic returns. Full GO fuses the
proper frames while retaining their connected labels. The scalar
stabilizer uses the existing decorated trace-negation calculation;
no finite-field coordinate or logarithm computation is added.

`eng/oracles/go-classes.mjs` queries 6,450 ordered families and 4,104
marked lifts in dimensions 2–10, on both odd residues and Witt forms.
It records exact multiplicity, centralizer and class-size coefficients,
rational marks, profile keys, native order and field capacities.
Dimensions at least four use the public common selector's IDs; plane
class profiles use the source's versioned identity encoder.
Independent checks use torus-normalizer semidirect products, the
tensor/Hermitian four-space inventories, trace-zero discriminants and
the regular A1 centralizer over q². Existing orthogonal scholarly and
MIT attribution remains applicable.

## Even-dimensional GSO ordinary values

The value engine uses MIT
[TsChevie 481a276](https://github.com/darkl/TsChevie/tree/481a276ce56b57e3a4de186a38fd93a02d811649/src/unipotent/class-functions).
`irreducible/gso/{GSOCharacterExpression,GSONonsquareTerms,GSOClass,
GSOExchangeSign}.ts` supplies the two multiplier charts, normalized
exchange recurrence, native term order and coupled spinor phases.
The common selector fixes the odd residue before presenting terms.

C# reuses the existing SO fixed-symbol expansions, signed torus matcher,
orthogonal Green providers, generic character arguments, exact phase
arithmetic and selected-family infrastructure. Square classes sum the
actual SO restrictions and attach the scalar determinant and spin-lift
powers. Nonsquare classes use an orthogonal return over q², its proper
determinant transport and the complement spinor lift for nonuniform
negative factors. Higher exchange signs follow the source's general
2-integrality recurrence rather than rank-specific tables.

`eng/oracles/gso-values.mjs` records 8,380 selected symbolic pairs,
27,188 term windows and 23,902 exact marked values in ranks 2, 3, 4
and 6, on both Witt forms and odd residues. Shared payloads retain all
ordered source queries. The general exchange sign is compared through
height four. Independent normalization checks use the split GL2 tensor
model, nonsplit Hermitian GL2(q²)/U1, the mod-two cuspidal trace and a
mixed nonuniform complement-spinor value. They include nonprime q=9.
All existing SO scholarly and MIT attributions remain applicable.

## Even-dimensional GSO ordinary character catalogs

The character catalogs use MIT
[TsChevie 481a276](https://github.com/darkl/TsChevie/tree/481a276ce56b57e3a4de186a38fd93a02d811649/src/unipotent/class-functions).
The relevant GSO and orthogonal selector algorithms are unchanged from
ff1fd766. `selection/orthogonal/Characters.ts` provides native ordering,
compressed multiplier inputs, fixed symbols and exact family counts.
`irreducible/gso/{GSOCharacterData.ts,full/GOCharacterParameters.ts}`
provides connected Clifford labels, multiplier relations and graph action.
The source class-independent coordinate validator checks the original
unreduced determinant and multiplier starts.

C# reuses the existing SO dual-family stream, exact Jordan degrees and
fixed-symbol providers. It retains both ordered SO constituents of an
induced GSO row and both extension labels over a single SO constituent.
Class selection replays the established GSO catalog; no class or degree
algorithm is duplicated. Marked representatives copy the original
integer starts with the native dimension, Witt form and residue ID.

`eng/oracles/gso-characters.mjs` records 9,520 exact ordered families and
40,408 source-validated mark sets in dimensions 4–10. Identical payloads
are shared across quadratic lifts without removing any source queries.
Independent degree inventories use the split tensor quotient of two GL2
groups by their common scalars and the nonsplit Hermitian quotient
GL2(q²)/U1, including nonprime fields. Polynomial degree-square identities
and the separate class inventory check completeness in the tested ranks.
Existing SO/MIT and scholarly attribution remains applicable.

## Even-dimensional proper orthogonal similitude classes

The fixed-multiplier GSO catalogs use MIT
[TsChevie ff1fd766](https://github.com/darkl/TsChevie/tree/ff1fd7664ddee8f224063f5743d8d02581f2f124/src/unipotent/class-functions).
`catalogs/orthogonal/GOClass{Marks,Records}.ts` supplies the common
diagonal action, canonical rational marks, scalar strata and centralizers.
`selection/orthogonal/Similitudes.ts` restricts to the proper component
and retains its two orientations. `irreducible/gso/{GSOClass.ts,
full/GOClassParameters.ts}` supplies the square and quadratic-return
charts, Witt forms and marked phase conditions.

C# reuses the existing SO unipotent factors, reciprocal trace pools,
trace-negation counts and signed-primary validation. The component
kernel shared with Sp uses the Type D local systems of defect divisible
by four. The fixed-multiplier count divides the native branch count by
(q−1)/2; it leaves the rational centralizer and proper class size intact.
The scalar orders in full GO and GSO are recorded separately.

`eng/oracles/gso-classes.mjs` queries the native public GSO class
selector and its exact catalog at the pinned revision. The fixture
records 5,702 ordered families and 3,936 valid marked representatives
in dimensions 4–10 on both Witt forms and residues. Coefficients are
compared exactly. Independent tests use the split four-space action
X↦A X B⁻¹, its common-scalar kernel, the nonsplit Hermitian GL2 chart,
very-even tensor axes and nonprime-field quadratic returns. Existing
SO/MIT and scholarly attribution remains applicable.

## Odd-dimensional orthogonal similitudes

GO/GSO use the MIT
[TsChevie revision 7664409](https://github.com/darkl/TsChevie/tree/7664409cfb17da9f66d215f86ddab6884a4c3a76/src/unipotent/class-functions).
The relevant source is unchanged from revision 6d3df4df.
`selection/orthogonal/OddDimension.ts` supplies the scalar fibre,
native identities, class/character counts and entry-point conventions.
`irreducible/orthogonal-variants/OrthogonalVariantExpression.ts`
appends the actual scalar character to the full SO expression.

C# reuses the existing odd SO class, Fourier/Green and specialization
engines. Generic degrees reuse the existing symplectic dual factors
and exact Jordan product. The scalar c in g=c h stays distinct from
the similitude multiplier c²; all SO rational marks remain attached
to h.

`eng/oracles/go-odd.mjs` queries exact source coefficients and
ordered phases for both names and both odd residue branches. Catalogs
cover ranks one through four; 5,348 symbolic pairs, 17,084 term windows
and 17,776 marked values use a shared exact expression payload pool.
Independent tests recover GO(3,3)=GSO(3,3)=S4×C2 with the native SO(3)
A1 labels, and verify class mass, degree-square sums, immutable replay
and exact scalar phases over nonprime fields. Existing SO scholarly
and MIT attribution remains applicable.

## Characteristic-two symplectic quotients

PSp/PGSp catalogs, native identities and quotient value charts follow MIT
[TsChevie 6d3df4df](https://github.com/darkl/TsChevie/tree/6d3df4df1cd40eef374df9e6bed78001a53e66ed/src/unipotent/class-functions):
`selection/symplectic/{Characters,Classes,Values}.ts`,
`ProjectiveSymplecticJordanCatalog.ts` and
`ProjectiveSymplecticJordanData.ts`. At even q the rational Sp
scalar kernel and residual scalar stabilizers are trivial. PGSp uses
the unique multiplier-root normalization and center-trivial GSp
extension. C# reuses the existing characteristic-two Sp/GSp catalogs,
Fourier/Green coefficients, formal arguments and exact phase engine.

`eng/oracles/symplectic-characteristic-two-quotients.mjs` reuses
compatible marked-profile selections from the GSp fixture and queries
both quotient APIs directly at the pinned source. It records 956
symbolic pairs, 3,155 ordered term windows and 2,929 exact marked values,
including correctly transported scalar lifts. Catalogs cover ranks one
through four.

Independent tests enumerate the 585 projective lines over
F8=F2[alpha]/(alpha³+alpha+1). The long-root-parabolic W(C2) parameters
(1|1) and (11|) identify symbols (0,2|1) and (1,2|0) before checking
values. Fixed and adjacent-image counts recover the degree-324 and
degree-260 constituents, their transvection and regular split values,
and the exact scalar-character normalization. This finite geometry is
test-only and performs no root search or discrete logarithm.

## Characteristic-two GSp catalogs and ordinary values

The exact oracle is MIT
[TsChevie revision 6d3df4df](https://github.com/darkl/TsChevie/tree/6d3df4df1cd40eef374df9e6bed78001a53e66ed/src/unipotent/class-functions).
The relevant code is unchanged from revision 3cf1acbf.
`selection/symplectic/{Characters,Classes,Values}.ts` supplies native
ordering, identities, the independent multiplier character and exact
counts. `EvenMixedPositions.ts` supplies the characteristic-two
normalization g/√μ; `EigenvalueSpecialization.ts` evaluates its
unique root as the q/2 power on F_q^×.

C# reuses the existing characteristic-two Sp catalogs and the common
Fourier/Green expansion. Formal GSp determinant arguments are collected
before isometry simplification, retaining source norm/Frobenius nodes
and the unique multiplier-root operation. The shared GL/GU determinant
transport and exact cyclotomic arithmetic apply to both characteristics.

`eng/oracles/gsp-characteristic-two.mjs` records complete catalog
metadata through rank four, 478 exact symbolic pairs, 1,578 native term
windows and 1,903 marked values. Independent tests check GL(2,q) counts,
class and degree mass identities, the direct-product scalar action,
nonuniform rational labels over F4, renamed/unit multiplier charts
and arbitrary-precision powers of two. Existing scholarly and MIT
attribution for the reused Sp/Green arithmetic remains unchanged.

## Characteristic-two Sp ordinary localization

The value route follows the MIT
[TsChevie revision 3cf1acbf](https://github.com/darkl/TsChevie/tree/3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6/src/unipotent/class-functions).
`irreducible/even-symplectic/{EvenCharacterExpansion,EvenMixedPositions,EvenUnipotentInputs,SymplecticCharacterExpression}.ts`
supply the type-A torus transform, residual induction and exact
determinant arguments. C# reuses its existing Sp Fourier/cycle expansion,
with the characteristic-two relative Green provider. A defect 2h+1
has full cuspidal rank h(h+1) at the unique root and integral shift
q^(h(h+1)/2). The odd-characteristic paired-root transport is unchanged.

`eng/oracles/sp-characteristic-two-values.mjs` records exact public
selector expressions, ordered term pages and marked values: all family
pairs in ranks one and two, selected mixed and proper-norm cases in
ranks three and four, and the rank-six higher-series support `84(11,11)`.
Independent tests use S3 and A5 character values, the complete S6
orthogonality identities, full existing unipotent columns in ranks two
and three, and nonzero opposite rational-component corrections.
The existing Sp/classical Springer scholarly and MIT references apply.

## Characteristic-two Sp Jordan and ordinary catalogs

The class and selector foundations follow the MIT
[TsChevie revision 3cf1acbf](https://github.com/darkl/TsChevie/tree/3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6/src/unipotent/class-functions).
`catalogs/{SymplecticClassCatalog,SymplecticSelfDualProfiles,TraceOrbitCounts}.ts`
supply the unique-root profiles and Artin–Schreier trace counts.
`selection/Reciprocal.ts` supplies native row and class order with
only the positive fixed dual symbol in characteristic two.

The C# implementation reuses its existing characteristic-two Springer
metadata and local class-size computation, retaining epsilon-zero parts
and rational component indices separately. The shared reciprocal
Möbius counter removes the unique trace y=0; the existing colored
distinct-orbit counter and GL/GU primary centralizers are unchanged.
Degrees use the existing Jordan product and positive unipotent degree.

`eng/oracles/sp-characteristic-two-catalog.mjs` records complete
ordered metadata through rank four and selected mixed profiles through
rank six from the public selector and native class catalog.
Independent checks use SL(2,2) ≅ S3, SL(2,4) ≅ A5, SL(2,8) and
Sp(4,2) ≅ S6, together with exact polynomial mass identities.
The existing classical Springer references and third-party MIT notices
remain applicable. This layer adds no ordinary value formula.

## Finite-image PSp ordinary descent

The PSp selector follows the MIT
[TsChevie revision 3cf1acbf](https://github.com/darkl/TsChevie/tree/3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6/src/unipotent/class-functions).
`selection/symplectic/{Characters,Classes,Values}.ts` retains individual
Sp marks, imposes the parity of the scalar exponent, and uses the
individual ordered Sp value engine. The group is the finite central
quotient Sp/{±I}, distinct from the full rational adjoint PGSp.

The shared `ReciprocalDescent.ts` parity pools and
`catalogs/projective/{ProjectiveSymplecticJordanData,ProjectiveTraceCounts}.ts`
supply the canonical root exchange, colored trace-negation counts and
decorated scalar stabilizers. Unlike the PGSp route, the class
normalization applies no simultaneous nonsquare similitude. The
centralizer is ScalarOrder·|C_Sp(lift)|/2. C# reuses its existing
Sp Green, Fourier/Jordan, Gauss and cyclotomic computations.

`eng/oracles/psp-selection.mjs` records exact public-selector metadata
through rank three at both odd residues, selected mixed nonuniform
rows in rank four, native IDs, ordered coefficient terms, term windows
and marked values. The fixed-residue source page omits the native
fixed-factor center sign; the fixture recovers that invariant from
the exact declared scalar offset. The existing Sp scholarly sources
below apply. Independent low-rank checks use the standard
identifications PSL(2,3) ≅ A4, PSL(2,5) ≅ A5 and PSL(2,9) ≅ A6,
their degree and class-size lists, the PSL(2,7) table, and the
quadratic values (1 ± √5)/2 in A5.

## Adjoint PGSp ordinary descent

The PGSp selector follows the MIT
[TsChevie revision 30a4cb03](https://github.com/darkl/TsChevie/tree/30a4cb03a71fdbf96b6f1a8c6aa1644063a0b32e/src/unipotent/class-functions).
The projective catalogs and symplectic formulas are unchanged from
`99d9c70a6a9c1b2b37bf02191a5955286cb2b61e`. The fixtures were regenerated
at both revisions, including the current shared Weyl providers; their
catalogs, symbolic expressions and marked values agree exactly.

`catalogs/projective/{ProjectiveTraceCounts,ScalarOrbitCounts}.ts` supplies
the exact trace-negation pools and colored invariant subsets.
Fixed primaries are selected singly; each nonfixed negation pair
receives one common partition. The C# counter reuses the existing
`TypeAJordanData.CountAssignments` for the two pools, retaining the
competition between different partition decorations.

`ProjectiveSymplecticJordanData.ts` supplies root exchange through the
single joint GSp similitude orbit. An unequal rooted profile is retained
once with scalar-order-one count T, rather than T/2. A fixed rooted profile
uses (T−F)/2 and F for scalar orders one and two. Rational centralizers
are the GSp centralizer divided by q−1 and multiplied by the scalar order.
The group is the full rational adjoint PGSp, of order |Sp|.

`selection/{ReciprocalDescent,symplectic/Characters,symplectic/Values}.ts`
supplies the parity pools, center equation, solution labels and dependent
multiplier phase. Selected values reuse the existing GSp expression
without a second Jordan or Green algorithm. Scalar-stratum validation
follows `ProjectiveSymplecticMixedSpectrum.ts` on full partition decorations
and the joint rational tuple.

`eng/oracles/pgsp-selection.mjs` records complete native metadata in ranks
one through three and a selected rank-four nonuniform row. Exact symbolic
terms, term windows, marked values and transported scalar lifts come from
the public selector. Independent tests use PGL(2,q) degree families and
involution class sizes, polynomial degree/class mass identities, and the
25 classes and order 51,840 of
[the GAP3 table U4(2).2](https://github.com/jmichel7/gap3-jm/blob/64365f30757f5374c86511b377d7d98eb15c1e02/tbl/ctounit3.tbl#L1451).
The existing GSp/Sp references and MIT attribution remain applicable.

## Common GSp ordinary selector

Native class order, labels and multiplier-branch multiplicities follow
`selection/symplectic/Classes.ts` at the pinned MIT
[TsChevie revision 99d9c70a](https://github.com/darkl/TsChevie/tree/99d9c70a6a9c1b2b37bf02191a5955286cb2b61e/src/unipotent/class-functions).
`selection/{Field,Selection,Primary}.ts` supply the versioned group/side
identifiers and ordered term windows. The C# selector reuses its existing
`FamilyIdentity`, `FamilyStream` and `PageWindow` implementations.
The supplied-class GSp engine below computes every selected value;
class-ID replay and paging introduce no separate character formula.

`eng/oracles/gsp-selection.mjs` binds the supplied-class regression
profiles to the actual public TypeScript selector. It records complete
class metadata through rank three on both odd residues and selected
higher-rank profiles, preserving the joint rational-label orbit and
mu/rho/free input order. Every selected expression is checked against
the existing exact coefficient/argument fixture before term pages
and exact cyclotomic values are recorded. Independent GL(2,9),
GSp(4,9) extension and nonuniform rank-four anchors use the same
mathematical references as the supplied-class tests.

## Odd-field GSp ordinary marked values

The supplied-class evaluator follows the MIT
[TsChevie revision 99d9c70a](https://github.com/darkl/TsChevie/tree/99d9c70a6a9c1b2b37bf02191a5955286cb2b61e/src/unipotent/class-functions).
`irreducible/even-symplectic/{SymplecticCharacterExpression,EvenCharacterExpansion}.ts`
supply the Fourier/Levi weights and determinant arguments.
`odd-symplectic/{OrthogonalSeries,SimilitudeSeries}.ts` supply the
fixed quadratic phases, scalar correction and simultaneous ordered
Sp pair for nonuniform negative symbols. The C# implementation reuses
the Sp Green matcher, symbol Fourier expansion and cyclotomic phase
engine; runtime values are computed from those algorithms.

The nonsquare-multiplier trace follows `ExchangedTraces.ts`. Return
cycles double in length without changing sign, realizing the second
Adams operation through signed Weyl character values. The cuspidal
exchange sign uses the source's recursive integral-augmentation rule.
`SymbolicElementArithmetic.ts` supplies the normalization of products,
integer powers, norms and Frobenius nodes. The formula preserves the
coupled multiplier-character relations from `DualCharacterDomain.ts`.

`eng/oracles/gsp-values.mjs` records exact coefficient arrays, native
character IDs, class labels, complete formal argument trees and marked
cyclotomic values. For the small default-multiplier cases it also
checks the complete public selector expression and specialization.
Independent GL(2,q) regressions use the regular elliptic value
−theta(x)−theta(x^q). The rank-two nonsquare extension anchor at q=3
is ±10 for the degree-30 rows of U4(2).2, as in the GAP3 table
(rows 15 and 16) cited by the source test
`test/ordinary-symplectic-selection.test.ts`. Nonprime fields include 9, 25
and 27. Existing licenses and scholarly references for the shared
Sp calculation remain in force.

## Odd-field GSp ordinary character families

The character catalog follows [TsChevie at 99d9c70a](https://github.com/darkl/TsChevie/tree/99d9c70a6a9c1b2b37bf02191a5955286cb2b61e/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`selection/symplectic/Characters.ts`, `Reciprocal.ts` and
`irreducible/spin-catalog/rows/Spectra.ts` supply the actual family
order, graph-orbit symbols and multiplier-twist stabilizers.
`irreducible/even-symplectic/DualCharacterDomain.ts` supplies the
scalar offset, free weights and unitary multiplier-generator relations.

Generic degrees use the prime-to-p Jordan product in
`SymplecticCharacterExpression.ts`. The C# implementation shares
that product with the even-SO degree provider and uses the existing
Sp residual Fourier row and orthogonal unipotent degrees. The regular
embedding stabilizer convention is the one cited in the source's
`odd-symplectic/SimilitudeSeries.ts`: Li,
[arXiv:2005.03916, Remark 2.4](https://arxiv.org/abs/2005.03916).

`eng/oracles/gsp-characters.mjs` obtains IDs and metadata from the
public ordinary selector and reads exact degrees at the identity.
It records complete ranks 1–3 and selected rank-four profiles on
both odd residue branches. Independent tests use the GL(2,q)
degree classification, fixed-multiplier class counts and exact
degree-square mass identities. No ordinary value table or runtime
TypeScript oracle is embedded.

## Odd-characteristic fixed-multiplier GSp classes

The catalog follows [TsChevie at 99d9c70a](https://github.com/darkl/TsChevie/tree/99d9c70a6a9c1b2b37bf02191a5955286cb2b61e/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
The relevant catalog and block-label algorithms are unchanged from
`f0307aafd07d9ff70b222ccb907dde8567c356fb`.

`catalogs/SymplecticClassCatalog.ts`, `PrimaryProfiles.ts`,
`TraceOrbitCounts.ts` and `SymplecticSelfDualProfiles.ts` supply the
ordered fixed-multiplier profiles, exact trace-pool multiplicities and
degree-two return convention. The joint rational-label action uses
`symbolic/symplectic/SymplecticBlockClasses.ts`. Centralizers use the
same return-field products and multiplier-image index as
`catalogs/projective/ProjectiveSymplecticJordanData.ts`, retaining the
GSp scalar factor q−1.

`eng/oracles/gsp-jordan.mjs` records every profile in ranks 1–3,
mixed profiles in rank 8, exact pool polynomials through degree eight,
and counts in rank 4. Class-size tests sum the fixed-multiplier fiber
to |Sp| as an exact polynomial identity. Independent regressions use
GSp(2,q) = GL(2,q), its fixed-determinant class sizes, and the simultaneous
action on two regular rank-one rational labels. Nonprime fields include
9, 25 and 27. The primary-polynomial interpretation follows
[D. E. Taylor, Conjugacy Classes in Finite Conformal Symplectic Groups (2021)](https://www.maths.usyd.edu.au/u/don/code/Magma/CSpConjugacy.pdf),
as cited by the TypeScript source. No Magma code or runtime class table
is embedded.

## Selector field counts and determinant branches

The field-size and determinant checks use [TsChevie at d0a523d8](https://github.com/darkl/TsChevie/tree/d0a523d82136a27f9014f6aaf1b7adbd89ab2dbf/src)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`algebra/FiniteField.ts` separates the extension degree from the characteristic.
The deterministic range of the first twelve strong probable-prime tests follows
[Sorenson and Webster, Theorem 1.1](https://arxiv.org/abs/1509.00864).
`selection/Multiplicity.ts` and `selection/type-a/Branches.ts` supply the
orbit capacity and field conditions. Central actions and kernel data follow
`RootDatumCoset.ts` and `irreducible/type-a/intermediate/{CentralKernel,IntermediateCatalog}.ts`.
The generator `eng/oracles/selector-fields.mjs` uses the public selector
and intermediate catalog, including cases from `ordinary-field-counts.test.ts`
and `ordinary-type-a-selection.test.ts`.

The determinant families use the same revision's
`irreducible/type-a/intermediate/{OrbitProfiles,OrbitCounts,IntermediateCatalog}.ts`
and `selection/type-a/Catalog.ts`. The allocation of distinct orbits
to partitions follows `catalogs/projective/ScalarOrbitCounts.ts`.
The central torus order uses Newton identities as in
`algebra/CharacteristicPolynomial.ts`, which credits Meinolf Geck,
Jean Michel, The Chevie Team and the contributors listed in
[Chevie.jl.txt](LICENSES/Chevie.jl.txt). The fixture generator
`eng/oracles/determinant-families.mjs` reads the public selector and
checks small fields against the intermediate quotient enumerator.

Canonical representatives follow the same revision's
`irreducible/type-a/intermediate/{CentralLattice,CentralKernel,Representatives,OrbitProfiles}.ts`.
The Smith pivot order follows `algebra/IntegerLattice.ts` and the torus
coordinates follow `rootdata/semisimple/tori/RationalTorusPoints.ts`.
The C# implementation tracks the action on the attachment and the dual
basis during the same reduction. The fixture generator
`eng/oracles/determinant-representatives.mjs` uses `intermediateTypeACatalog`
and the projective image conventions of `selection/type-a/{Catalog,Projector}.ts`.
The transport tests include cases from `intermediate-type-a-catalog.test.ts`,
`intermediate-type-a-masses.test.ts` and `ordinary-type-a-centre.test.ts`.

## Even SO class orientation and torus transport

The class foundation follows
[TsChevie at f0307aaf](https://github.com/darkl/TsChevie/tree/f0307aafd07d9ff70b222ccb907dde8567c356fb/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`catalogs/orthogonal/EvenOrthogonalJordanCatalog.ts` supplies the
class order and canonical records. The connected-label orbits and
orientation checks use `symbolic/orthogonal/EvenOrthogonalJordanLabels.ts`.
The class-splitting criterion is Fulman–Guralnick, Lemma 3.15, as
cited in that source.

The two determinant transports follow
`symbolic/signed-cycles/SignedBlockMatching.ts` and
`SignedCycleMatching.ts`. Fixed-block coefficients use
`symbolic/orthogonal/OrthogonalBlockGreen.ts`, including the SO(4)
pure-swap normalization in `type-d/so4/SO4Data.ts`.
The generator `eng/oracles/so-even-orientation.mjs` binds the source's
actual vector root frame before comparing words, symbolic coefficients,
formal atoms and marked values. Independent tests use the A₁ × A₁
Green coefficients and their determinant-one products.

## Even SO ordinary dual symbols and Fourier/Jordan expansion

The dual catalog and expansion follow
[TsChevie at f0307aaf](https://github.com/darkl/TsChevie/tree/f0307aafd07d9ff70b222ccb907dde8567c356fb/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
The row order, graph-orbit symbols and component marks use
`selection/orthogonal/Characters.ts`,
`irreducible/orthogonal/OrthogonalCharacterDomain.ts` and
`irreducible/orthogonal/OrthogonalPairedExpansion.ts`. The exact expansion
uses `OrthogonalCoreExpansion.ts`, `OrthogonalPairedExpansion.ts`,
`OrthogonalCharacterTori.ts` and `irreducible/ClassicalSymbolExpansion.ts`.
The local Fourier normalization follows Waldspurger, Astérisque 269,
§§2.1 and 3.7–3.8, as implemented in those modules. Native SO(4) product
axes use `type-d/so4/SO4Data.ts`. The type D symbol and preferred-extension
sources retain the Chevie.jl attribution listed below.

`eng/oracles/so-even-characters.mjs` reads the public selector and native
expansion at this fixed revision. It records exact ordered metadata for
936 families in ranks 2–4 and 415 normalized expansions. The separate
seed fixture records eight component-marked nonuniform expressions and
exact values at q = 3, 5 and 9. C# tests localize these seeds with the
existing generalized Green functions. Independent checks use the
A₁ × A₁ ordinary characters on the two very-even classes and the identity
that the sum of character degree squares equals the group order.

## Even SO ordinary localization and exact specialization

The localized evaluator uses the same
[TsChevie f0307aaf revision](https://github.com/darkl/TsChevie/tree/f0307aafd07d9ff70b222ccb907dde8567c356fb/src/unipotent/class-functions/irreducible/orthogonal)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`OrthogonalCharacterExpression.ts` transports each first character with
its torus embedding. `OrthogonalTraceMatches.ts` supplies the signed
local defects, nonsplit interval masks and component-character column
normalization. `OrthogonalSpinorPhase.ts`, `OrthogonalCharacterArguments.ts`
and `OrthogonalCharacterTerms.ts` provide the shared quadratic phases,
folded determinant norms and ordered collection. These operations reuse
the same C# exact phase and Green providers as odd SO and Sp.

`eng/oracles/so-even-values.mjs` records 3,678 ordered symbolic pairs,
4,797 marked points in ranks 2–4 and four rank-eight norm/embedding cases.
Each marked result includes the coefficient, character phase and exact
contribution of every term in encounter order. Class inputs come directly
from the source's native norm-constrained catalog records. The independent
regressions use A₁ × A₁ product characters on very-even classes and the
induced rank-one pair with a nonzero cuspidal SO(4) correction on a mixed
SO(6) class. The existing split and nonsplit unipotent tables supply a
separate exact regression for the pure positive dual series.

## Even SO common selector and compressed representatives

The selector integration follows the same
[TsChevie f0307aaf revision](https://github.com/darkl/TsChevie/tree/f0307aafd07d9ff70b222ccb907dde8567c356fb/src/unipotent/class-functions/selection)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`Field.ts` and `Selection.ts` define the sorted group key, URI-encoded
family IDs, replay, last-pair cache and ordered term windows.
`orthogonal/{Characters,Columns,Isometries,Values}.ts` supply the
component and embedding marks, coupled connected representatives,
field-residue normalization and native evaluator binding. `Primary.ts`
resolves the quadratic sign of −1 without changing term order.
The C# selector delegates family construction and all mathematical
values to the existing catalogs and supplied-class evaluator.

`eng/oracles/so-even-selector.mjs` records 1,888 character records and
1,888 class records across both forms and residues. These include all
families in ranks 2–4 and selected rank-five cases. It compares 1,156
ordered symbolic pairs, term-page continuations and 1,670 marked values
through the public TypeScript selector. The independent rank-five
component projector uses the two rational regular classes on each
SO(4) fixed space to isolate the cuspidal contribution of an SO(8)
line Levi in SO(10). Field counts and immutable marked snapshots also
exercise arbitrary-precision extensions and ID replay.

## Ordinary odd-dimensional SO values

The evaluator follows the odd-dimensional route in
[TsChevie at 1782610c](https://github.com/darkl/TsChevie/tree/1782610c2ca606db3adbe961dbdbd76a5e7d2315/src/unipotent/class-functions/irreducible/orthogonal)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
The sources are `OrthogonalCharacterExpression.ts`,
`Orthogonal{Core,Paired}Expansion.ts`, `OrthogonalTraceMatches.ts`,
`OrthogonalSpinorPhase.ts` and `OrthogonalCharacterArguments.ts`.
The fixed-block provider also uses
`symbolic/orthogonal/OrthogonalBlock{Classes,Green}.ts`. The
localized Fourier normalization and interval-character signs follow
Waldspurger, Astérisque 269, §§2.1, 3.7–3.8 and VIII.11–12, as
implemented in these TypeScript modules.

The generator `eng/oracles/so-odd-values.mjs` compares the public
selector and a supplied native norm example at this pinned revision.
The nonuniform line-Levi and defect-five seed checks also use
`test/orthogonal-character-cores.test.ts`. The independent rank-one
check uses the ordinary character table of S₄ under SO(3, 3) ≅ S₄.

## Reciprocal families in odd characteristic

The joint Sp and odd-dimensional SO catalog follows
[TsChevie at 1782610c](https://github.com/darkl/TsChevie/tree/1782610c2ca606db3adbe961dbdbd76a5e7d2315/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`selection/Reciprocal.ts` specifies the two streams and the Sp expression
binding. `catalogs/{PrimaryProfiles,TraceOrbits,TraceOrbitCounts}.ts`
specify the signed shapes, trace marks and multiplicities.
`irreducible/spin-catalog/rows/Spectra.ts` and
`irreducible/orthogonal/OrthogonalPairedExpansion.ts` give the ordered
fixed symbols. The rational blocks and centralizers use
`catalogs/orthogonal/{OddOrthogonalJordanCatalog,OrthogonalJordanData}.ts`
and `symbolic/orthogonal/OrthogonalBlockClasses.ts`. The generator
`eng/oracles/reciprocal-selection.mjs` derives the two reciprocal
fixtures from the public selector at this revision.

## Type A term pages

Paging and direct marked selection follow [TsChevie at 1782610c](https://github.com/darkl/TsChevie/tree/1782610c2ca606db3adbe961dbdbd76a5e7d2315/src/unipotent/class-functions/selection)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`Selection.ts` supplies the window, ID replay and single-pair cache
semantics. `Primary.ts`, `Exact.ts` and `type-a/Projector.ts` define
the terms, point inputs and central coordinate choices. The generator
`eng/oracles/type-a-pages.mjs` checks the older stored pairs against
the public selector at this revision. Central digit and expansion tests
also use examples from `ordinary-type-a-centre.test.ts`.

## Determinant projectors and central phases

The symbolic pair evaluator follows [TsChevie at 95dd2601](https://github.com/darkl/TsChevie/tree/95dd2601088979c4521cb63c4d5c9a54b5f5b671/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`selection/type-a/{Projector,Gauss}.ts` give the field cases and term
order. Within `irreducible/type-a`, the quotient and phase conventions
follow `IntermediateTypeA.ts`, `IntermediateTypeAExpression.ts` and
`intermediate/Evaluation.ts`. The absolute-trace normalization and signed
powers follow `ordered/{LinearTraceGauss,OrderedTracePolynomial,TraceWeights}.ts`.

The fixture generator `eng/oracles/determinant-expressions.mjs` uses
`ordinaryCharacterSelector` for the ordered expressions and exact values
and `intermediateTypeACatalog` for the resolved phase polynomials. It
includes cases from `ordinary-type-a-selection.test.ts` and
`ordinary-type-a-centre.test.ts`. The Hermitian trace differences come
from `intermediate-type-a-catalog.test.ts` and its independent calculation
in `test/fixtures/finite-field/UnitaryPlaneTraces.ts`.

## Ordinary GL and GU family selection

The selector follows [TsChevie at b4758da8](https://github.com/darkl/TsChevie/tree/b4758da8c762c2bf8af754dcc20051fb264cf060/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`GeneralLinearClasses.ts` gives the primary multiset order.
`selection/{Linear,Field,Selection}.ts` define the two catalogs,
versioned identifiers and paging. The generator
`eng/oracles/linear-selection.mjs` calls the public
`ordinaryCharacterSelector` at that revision for the symbolic test
vectors. The underlying Jordan data and expansions retain the sources
listed below.

The marked values follow the same revision's
`irreducible/type-a/{GeneralLinearCharacter,UnitaryCharacter,LinearCharacterDomain}.ts`,
`irreducible/CharacterPhases.ts`, `symbolic/EigenvalueSpecialization.ts`
and `algebra/FiniteField.ts`. The generator `eng/oracles/linear-specialization.mjs`
uses the native expressions and selector, including cases from
`ordinary-selection.test.ts`, `ordinary-field-counts.test.ts` and
`unitary-ordinary.test.ts`. For the independent elliptic character
checks see [Proposition 7.1](https://doi.org/10.1007/s00209-022-03193-3)
on regular semisimple values and
[Ennola, §7](https://www.acadsci.fi/mathematica/1963/no323pp01-35.pdf#page=29)
on the unitary group in three variables.

## Rational Jordan classes for GL

The named class input and the class polynomials follow
[TsChevie](https://github.com/darkl/TsChevie/tree/b571793bf14802032bca49727c4fa7492c8331e7/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
`GeneralLinearClasses.ts` and `catalogs/{PrimaryProfiles,PrimaryCounting}.ts`
supply the ordering, centralizer and multiplicity formulas.
`symbolic/{SymbolicElements,PrimarySpectrum,signed-cycles/TypeAPrimaryMatching}.ts`
supply the identifier, normalization and Frobenius conventions for named
representatives. The generator `eng/oracles/gl-jordan.mjs` uses these
helpers to produce the test fixture `gl-jordan.json`.

The unipotent character column specializes the same revision's
`irreducible/type-a/{GeneralLinearCharacter,LinearCharacterExpansion}.ts`
and `symbolic/signed-cycles/{LinearBlocks,SignedBlockMatching}.ts`
to a single degree-one dual factor with trivial character. The C#
implementation groups assignments by relative cycle partitions and
uses the split Green tables below. The generator
`eng/oracles/gl-unipotent-columns.mjs` sums the coefficients returned
by `generalLinearCharacterExpression` with every torus character value
equal to one.

The formal Deligne–Lusztig sum follows the cycle orientation, allocation
and Frobenius conventions in `symbolic/{GeneralLinearExpression,GeneralLinearTerms}.ts`.
The primary Green factors use `GeneralLinearDeligneLusztig.ts` and
`../type-a/TypeAGreenValues.ts` at the same TsChevie revision. See also
P. Deligne and G. Lusztig, *Representations of reductive groups over finite
fields*, Annals of Mathematics 103 (1976), Theorem 4.2. The generator
`eng/oracles/gl-deligne-lusztig.mjs` records the ordered torus arguments
of `deligneLusztigExpression` and checks the sum of their coefficients
against `deligneLusztigCharacter` with the trivial character.

The ordinary GL evaluator follows Green's dual partition parametrization
and the pinned TsChevie implementation in
`irreducible/type-a/{GeneralLinearCharacter,LinearCharacterDomain,LinearCharacterExpansion}.ts`.
The determinant arguments follow `symbolic/SymbolicElementArithmetic.ts`
and the point order follows `symbolic/signed-cycles/SignedBlockMatching.ts`.
The degree formula uses the split hook products of `../type-a/TypeADegrees.ts`,
which credits Chevie.jl (MIT, see [LICENSES](LICENSES)).
The fixture generator `eng/oracles/gl-ordinary.mjs` reads the exact
coefficients and formal arguments of `generalLinearCharacterExpression`.

The PGL descent follows `ProjectiveLinearCharacterExpression` in
`irreducible/type-a/LinearCharacterDescent.ts` at the same TsChevie
revision. The scalar order condition comes from
`catalogs/projective/ProjectiveCatalogOperations.ts`. The checks on
supplied dual exponents follow `irreducible/type-a/LinearCharacterDomain.ts`.
The generator `eng/oracles/pgl-ordinary.mjs` uses the projective API
and the PGL(2, 3) example from `test/type-a-ordinary-descent.test.ts`.

The SL restriction follows `SpecialLinearCharacterExpression` in
`irreducible/type-a/LinearCharacterDescent.ts` and the same dual domain.
The determinant and relative labels follow `catalogs/DeterminantClassLabels.ts`,
`catalogs/DeterminantJordanCounts.ts` and `symbolic/signed-cycles/TypeACycles.ts`.
The stabilizer test adapts `catalogs/projective/ScalarStabilizer.ts`
to rational determinant twists, which preserve Frobenius periods.
The prime power check follows `src/algebra/FiniteField.ts`.
The generator `eng/oracles/sl-ordinary.mjs` includes the SL(2) and SL(4)
cases from `test/type-a-ordinary-descent.test.ts` at the pinned revision.

The PSL descent uses the `psl` condition in the same
`LinearCharacterDescent.ts`. The modulus in `DeterminantJordanCounts.ts`
specialized to one block of size n gives the order of the SL center.
The generator `eng/oracles/psl-ordinary.mjs` records the symbolic
terms and checks exact values under central translation and determinant
twisting using TsChevie’s `specialLinearCharacterExpression`.

The ordered SL formulas follow the pinned TsChevie files
`irreducible/type-a/{OrderedLinearCharacter,OrderedLinearTypes,LinearTraceDomain,LinearTraceComponents,LinearTraceGauss}.ts`.
The Fourier weights use Ramanujan sums. The Gauss product pairs
inverse characters and applies the Hasse–Davenport lifting formula
to the quadratic sum. The generator `eng/oracles/ordered-sl.mjs`
uses the public ordered SL API and cases from `test/ordered-sl-values.test.ts`,
including the Whittaker and determinant-origin conventions.

Ordered PSL descent combines the central condition in
`LinearCharacterDescent.ts` with the ordered trace checks in
`LinearTraceDomain.ts`. The lift and determinant-mark conventions
follow TsChevie’s `docs/split-sl-traces.md` and
`docs/type-a-character-values.md`. The same generator checks the
ordered PSL values on every central translate of each accepted lift.

## Rational Jordan classes for GU

The unitary isometry convention follows the same pinned TsChevie revision
(MIT, see [LICENSE](LICENSE)). The order and exact-period formulas use
`GeneralLinearClasses.ts` and `catalogs/UnitaryClassCatalog.ts` under
`src/unipotent/class-functions`. The field and norm declarations and signed
orbit conditions follow `symbolic/PrimarySpectrum.ts` and
`symbolic/signed-cycles/{SignedCycleData,TypeAPrimaryMatching}.ts`.
The generator `eng/oracles/gu-jordan.mjs` calls `unitaryClassTypes` and
`classInfo` for supplied profiles and records the ordered signed phases
as inequalities in `gu-jordan.json`.

The unitary column specializes TsChevie’s
`irreducible/type-a/{UnitaryCharacter,LinearCharacterExpansion}.ts` to
one degree-one dual orbit with trivial character. The local Green factors
follow `symbolic/signed-cycles/LinearBlocks.ts` and
`../type-a/TypeAGreenValues.ts`. For the Lusztig–Srinivasan normalization
see N. Thiem and C. R. Vinroot, [arXiv:math/0511220v1](https://arxiv.org/abs/math/0511220v1), Theorems 4.1–4.3
and 5.1. The generator `eng/oracles/gu-unipotent-columns.mjs` sums the
exact coefficients of `unitaryCharacterExpression` with all torus
character values equal to one.

The formal GU Deligne–Lusztig expression follows TsChevie’s
`symbolic/TorusCharacterCharts.ts` and the matching routines under
`symbolic/signed-cycles` (MIT). `TypeACycles.ts` gives the cycle order,
`TypeAPrimaryMatching.ts` and `SignedBlockMatching.ts` give the ordered
choices of representatives and conjugates, and `LinearBlocks.ts` supplies
the local Green factors. The generator `eng/oracles/gu-deligne-lusztig.mjs`
uses `deligneLusztigExpression` and `cyclicTorusCharacterParameters` for
the ordered symbolic data and `lusztigInduction` for the decomposition
with trivial torus character.

The ordinary GU evaluator follows the same TsChevie revision (MIT).
`irreducible/type-a/{UnitaryCharacter,LinearCharacterDomain,LinearCharacterExpansion}.ts`
supply the signed dual labels, centralizer degree factors, Weyl sign and
determinant formulas. The signed norm conversion follows
`docs/type-a-character-values.md` and the product order follows
`symbolic/SymbolicElementArithmetic.ts`. See the Thiem–Vinroot reference
above for the normalization. The generator `eng/oracles/gu-ordinary.mjs`
records exact terms and character degrees from `unitaryCharacterExpression`,
including cases from `test/unitary-ordinary.test.ts`.

Full PGU descent follows TsChevie’s
`irreducible/type-a/{UnitaryCharacterDescent,LinearCharacterDomain}.ts`
and `catalogs/projective/ScalarStabilizer.ts` (MIT). The latter checks
the scalar order using eigenvalue phases decorated by Jordan partitions.
The generator `eng/oracles/pgu-ordinary.mjs` uses
`projectiveUnitaryCharacterExpression` and checks scalar-related lifts
of the PGU(2, 3) and PGU(4, 3) examples from `test/unitary-ordinary.test.ts`.
Both GU generators use `eng/oracles/gu-character-data.mjs` to preserve
the order and nesting of norm arguments.

The SU restriction follows the same TsChevie revision (MIT).
`irreducible/type-a/UnitaryCharacterDescent.ts` gives the signed
determinant twists and the irreducibility condition.
`catalogs/{DeterminantClassLabels,DeterminantJordanCounts}.ts` and
`symbolic/signed-cycles/TypeACycles.ts` give the class labels and
determinant equation. The dual stabilizer calculation follows
`irreducible/type-a/LinearCharacterDomain.ts` and
`catalogs/projective/ScalarStabilizer.ts`. The fixture generator
`eng/oracles/su-ordinary.mjs` uses `determinantOneJordanClass` and
`specialUnitaryCharacterExpression` to check the class and row conditions.

For PSU, the same sources give the SU center order and the scalar
condition on the original dual exponents. `eng/oracles/psu-ordinary.mjs`
uses the `psu` descent option of `specialUnitaryCharacterExpression`
and compares the exact character products across central translates.

The ordered SU formula follows `irreducible/type-a/OrderedUnitaryCharacter.ts`
and `UnitaryTraceComponents.ts` in the same MIT-licensed revision.
The permutation, compression and quadratic Gauss sum follow
`LinearTraceDomain.ts`, `LinearTraceComponents.ts` and `LinearTraceGauss.ts`.
The [unitary Clifford trace guide](https://github.com/darkl/TsChevie/blob/b571793bf14802032bca49727c4fa7492c8331e7/docs/unitary-clifford-traces.md)
gives the regular Whittaker normalization, Hermitian cut and trace
formula in equations (1)–(5), with references to Bonnafé and
Thiem–Vinroot. `eng/oracles/ordered-su.mjs` uses the public ordered
SU API and includes cases from `test/ordered-su-values.test.ts`.
For ordered PSU values it uses the same API with `descent: 'psu'`
to check the SU center, central translates and changes of Hermitian
cut origin against the ordered SU terms.

## Rational Jordan classes for Sp in odd characteristic

The profile and trace conventions follow
[TsChevie](https://github.com/darkl/TsChevie/tree/b571793bf14802032bca49727c4fa7492c8331e7/src/unipotent/class-functions)
(MIT, copyright 2026 Elad Zelingher, see [LICENSE](LICENSE)).
The sources are `catalogs/{SymplecticClassCatalog,SymplecticClassParameters,SymplecticSelfDualProfiles}.ts`,
`catalogs/{PrimaryProfiles,TraceOrbitCounts,TraceOrbits}.ts` and
`symbolic/symplectic/SymplecticBlockClasses.ts`. The centralizer product
uses `GeneralLinearClasses.ts` and the symplectic Springer data credited
below. For the reference polynomials, `eng/oracles/sp-jordan.mjs` calls
the product and size helpers in `catalogs/projective/ProjectiveSymplecticJordanData.ts`
with scalar and similitude indices equal to one. This keeps the Sp
centralizer and the original rational columns.

### Symbolic Sp Deligne–Lusztig values

The signed torus action and matching order follow the same pinned MIT
TsChevie sources under `symbolic/signed-cycles/{SignedCycleData,SignedCycleMatching,SignedBlockMatching,LinearBlocks}.ts`.
The symplectic factors follow `symbolic/symplectic/{SymplecticSemisimpleCycles,SymplecticSelfDualBlocks,SymplecticBlockGreen,SymplecticGreen}.ts`.
The formal character labels follow `symbolic/TorusCharacterCharts.ts`.
The generator `eng/oracles/sp-deligne-lusztig.mjs` records arguments and
coefficients from `deligneLusztigExpression` on the profiles returned by
`symplecticClassTypes`, with moduli from `cyclicTorusCharacterParameters`.

### Unipotent characters on Sp Jordan classes

The column calculation follows the same pinned MIT TsChevie sources in
`irreducible/{SymplecticJordanPolynomials,SymplecticLeviModel}.ts` and
`irreducible/odd-symplectic/{CoreValues,LocalTraces,TypeAValues}.ts`.
For rational Levi induction, the C# implementation multiplies signed
power sums before converting back to the bipartition basis. See
`lusztig/ClassicalLusztig.ts` and `shared/SignedSchur.ts` under `src/unipotent/levi`
in TsChevie, with Chevie.jl conventions from Jean Michel and Goetz Pfeiffer
(C) 1994–2012 and the MIT notices in [LICENSES](LICENSES).

The normalization of the two self-dual factors follows J.-L. Waldspurger,
[Une conjecture de Lusztig pour les groupes classiques](https://www.numdam.org/item/MSMF_2004_2_96__1_0/),
Theorem 5.1 and Proposition 13.2. The [TsChevie discussion of odd fields](https://github.com/darkl/TsChevie/blob/b571793bf14802032bca49727c4fa7492c8331e7/docs/unipotent-mixed-values.md#normalization-across-odd-fields)
describes the preferred extension and compatibility under Frobenius powers.
The generator `eng/oracles/sp-unipotent-columns.mjs` records the actual
character values returned by `unipotentCharacterValues` on supplied profiles.

### Regular toral characters of Sp

The regular toral case uses the multiplicity-one factors of the pinned
TsChevie `symplecticCharacterExpression` with characteristic parameter 0
and residual rank zero. The sign and reciprocal orbit conditions follow
`irreducible/even-symplectic/{DualCharacterDomain,EvenCharacterSpecialization}.ts`.
The ordering follows `SymplecticCharacterExpression.ts` in that directory
and `symbolic/SymbolicElementArithmetic.ts`. These MIT sources implement
the [ordinary row conventions](https://github.com/darkl/TsChevie/blob/b571793bf14802032bca49727c4fa7492c8331e7/docs/symplectic-character-formulas.md)
for signed Levi induction. The torus case uses the Deligne–Lusztig
irreducibility theorem for characters in general position.

The generator `eng/oracles/sp-regular-characters.mjs` uses that ordinary
character API for degrees, ordered terms and validation of supplied marks.
Atom tuples refer to the symbolic Sp Deligne–Lusztig fixture above.

### Ordinary Sp characters with GL and GU dual factors

The residual-rank-zero calculation follows the same pinned MIT TsChevie
sources under `irreducible/even-symplectic`, using characteristic parameter
0 for odd fields. See `EvenCharacterExpansion.ts`, `EvenMixedPositions.ts`,
`DualCharacterDomain.ts` and `SymplecticCharacterExpression.ts`.
The determinant normalization follows `symbolic/SymbolicElementArithmetic.ts`.
The [signed Levi formulas](https://github.com/darkl/TsChevie/blob/b571793bf14802032bca49727c4fa7492c8331e7/docs/symplectic-character-formulas.md)
describe the reduction to type A and the determinant on each return cycle.

The C# calculation uses the symmetric-group characters and unitary signs
credited below, with the signed Sp torus matcher for the class side. It
applies the same expansion at the identity for the degree polynomial.
`eng/oracles/sp-levi-characters.mjs` records the ordered symbolic results
and mark checks from the ordinary TsChevie API.

For positive residual rank, the row order and mixed classes follow
`SymplecticCharacterExpression.ts` and `EvenMixedPositions.ts` in the same
source tree. The singleton Fourier family criterion and signed Weyl
characters use `src/unipotent/classical/characters/{ClassicalSymbols,SignedCharacters}.ts`.
By transitivity of Lusztig induction, the C# implementation can expand
each such residual row in trivial torus characters with weights
χ(w)/|C_W(w)|, one per signed cycle type. The same oracle script records
the family membership and compares against the direct TsChevie formula.

For nonsingleton families the same expansion uses the full Fourier row.
The paired local traces follow `irreducible/odd-symplectic/{CoreValues,LocalTraces}.ts`
and the Waldspurger normalization cited above. In defect 2h + 1, reserve
rank t = h(h + 1)/2 on each self-dual class space and multiply the two
unshifted relative Green values by qᵗ. For odd h the preferred extension
changes the sign of negative inducing cycles on those spaces and negative
residual cycles on linear or unitary spaces. Only defect one occurs at
the identity, which determines the degree polynomial.

### Ordered orthogonal factors for Sp

The individual Sp calculation follows the MIT TsChevie sources
`irreducible/ClassicalSymbolExpansion.ts` and
`irreducible/odd-symplectic/{InvolutionSeries,InvolutionFourier,OrderedSymbolExpansion,InvolutionSeriesPositions,LocalTraces}.ts`.
See the [ordered symbol formulas](https://github.com/darkl/TsChevie/blob/b571793bf14802032bca49727c4fa7492c8331e7/docs/symplectic-character-formulas.md)
and Waldspurger §§2.1, 3.10, 4.11, 5.1 and 13.2 cited above.

For a singleton positive family and two negative singles, the ordered
Fourier transform has four columns of signed half-defect 1, 0, 0, −1.
The two outer columns require a rank-one local trace at −1 and +1,
respectively. The Gauss root is positive real or positive imaginary
according to the residue of q modulo four. Keeping these columns
distinguishes the two diagonal conjugates. Equal negative rows have
just one column of defect zero.

For the full ordered negative family, the same transform distributes
each single entry between the two rows. With positive defect one,
a column of signed half-defect b on the negative side has local heights
max(−b, b − 1) at +1 and max(b, −b − 1) at −1. Each height h requires
rank t = h(h + 1)/2 and contributes a local shift (t − e)/2, where
e is the sum of the first h squares. Combining both shifts with the
Gauss root powers leaves q to the power floor(b²/2) and one Gauss root
for odd b. The sign includes the split normalization for each height
congruent to two modulo four, as in `InvolutionSeriesPositions.ts`.

For general positive rows, `ClassicalSymbolExpansion.ts` identifies
transposes on the odd-defect side and retains the longer row first.
For defects 2a + 1 and 2b, put c = (−1)ᵃ b and H(x) = max(x, −x − 1).
The local heights are H(a − c) and H(a + c) in root order +1, −1.
Their triangular ranks sum to a(a + 1) + b². The two signed Weyl
averages use the coordinate sign to the powers a + b and
b + [b < 0] + 1, respectively, following the
[combined formula](https://github.com/darkl/TsChevie/blob/b571793bf14802032bca49727c4fa7492c8331e7/docs/symplectic-character-formulas.md#the-formula).

### Specialization of ordinary Sp expressions

The exact values follow the pinned MIT TsChevie
`irreducible/even-symplectic/EvenCharacterSpecialization.ts`,
`symbolic/EigenvalueSpecialization.ts` and
`irreducible/odd-symplectic/InvolutionSeries.ts`. The evaluator combines
Frobenius, norm and reciprocal powers in ℚ/ℤ before converting a term
to a root of unity. For ordered rows it uses the positive real or
positive imaginary Gauss root in the normalization cited above.
Square factors enter the cyclotomic coordinates as in
`src/algebra/CyclotomicHalfPolynomial.ts`.

## Split GL Green functions and unipotent character values

- [TsChevie](https://github.com/darkl/TsChevie/tree/b571793bf14802032bca49727c4fa7492c8331e7)
  (MIT, copyright 2026 Elad Zelingher, same [license](LICENSE)) supplies
  the algorithm and public reference. Under `src/unipotent/`, the relevant
  files are `classical/characters/SymmetricCharacters.ts`, `green/GreenKernel.ts`,
  and `type-a/{TypeAProducts,TypeAFactorization,TypeAValues,TypeAProvider}.ts`.
  The C# version uses exact polynomial elimination for the diagonal split GL case.
- The conventions follow Chevie.jl (`src/Ucl.jl` and `src/tbl/weyla.jl`,
  retaining Jean Michel & Goetz Pfeiffer (C) 1994–2001) and GenLinearAlgebra.jl.
  Both are copyright 2025 Jean Michel and contributors. Their MIT notices
  from TsChevie are included in [LICENSES](LICENSES) and in the NuGet package.
- As in `TypeAValues.ts`, the unipotent character restrictions use the X
  factor of the pairing directly, before the Green row transform.
- `gl-green.json` and `gl-unipotent.json` under `tests/Chevie.Tests/Fixtures`
  contain symbolic GL output from the pinned TsChevie API. The generator
  checks GL(2) through GL(9)
  against the Chevie.jl cases in TsChevie's `test/fixtures/oracles/type-a.json`
  and `type-a-higher.json` at Chevie.jl revision
  `00aacd4d90da277a3ea1567802c254d94c052cc9`. Chevie.jl's MIT notice
  applies to those fixtures. No test data is included in the NuGet package.

## Unitary Green functions and unipotent character values

- The same MIT-licensed TsChevie revision supplies the unitary conventions
  in `src/unipotent/type-a/{UnitaryProvider,CyclicTypeAValues,TypeADegrees}.ts`
  and the 2-core and 2-quotient labels in `src/unipotent/type-a/UnitaryPartitions.ts`
  and `src/unipotent/classical/characters/PartitionNames.ts`. These follow
  Chevie.jl's `src/Ucl.jl`, `src/Symbols.jl` and `src/tbl/weyl2a.jl`, retaining
  Frank Luebeck & Jean Michel (C) 1992–2001 and copyright 2025 Jean Michel
  and contributors. See [the MIT notice](LICENSES/Chevie.jl.txt).
- `gu-green.json` and `gu-unipotent.json` under `tests/Chevie.Tests/Fixtures`
  record the public TsChevie unitary isometry tables. The generator checks
  both against `test/fixtures/oracles/unitary-values.json` from the pinned TsChevie tree.
  That fixture identifies Chevie.jl revision
  `a0a6890387c924be4e12cf6857c9ede87456be10` and additionally credits
  Jean Michel & Goetz Pfeiffer (C) 1994–2012 under the same MIT license.

## Symplectic Green functions and unipotent character values in odd characteristic

- The C# implementation follows the same pinned MIT TsChevie revision.
  Under `src/unipotent/`, the Green normalization and component expansion
  follow `green/{GreenKernel,SpringerGreen}.ts` and
  `classical/{ClassicalFamily,ClassicalBCData}.ts`. The signed characters,
  symbols and Jordan types follow `classical/characters/{SignedCharacters,ClassicalSymbols}.ts`
  and `classical/springer/{ClassicalSpringer,ClassicalClassParameters}.ts`.
  The common C# kernel solves the polynomial blocks by fraction-free
  elimination.
- Chevie.jl conventions come from `src/Ucl.jl`, `src/Symbols.jl` and
  `src/tbl/weylbc.jl`, retaining Jean Michel & Goetz Pfeiffer (C) 1994–2012.
  The colored partition order follows Combinat.jl 0.1.6. The corresponding
  MIT licenses for [Chevie.jl](LICENSES/Chevie.jl.txt),
  [GenLinearAlgebra.jl](LICENSES/GenLinearAlgebra.jl.txt) and
  [Combinat.jl](LICENSES/Combinat.jl.txt) retain copyright 2025 Jean Michel
  and contributors.
- Unipotent restrictions follow the principal series selection in
  `ClassicalBCData.ts`, the character transform in `ClassicalFamily.ts`
  and the odd-defect symbol families in `characters/ClassicalSymbols.ts`.
  These use the conventions of Chevie.jl `src/Symbols.jl` and
  `src/Families.jl` under the same MIT license.
- `sp-green.json` and `sp-unipotent.json` in `tests/Chevie.Tests/Fixtures`
  record the pinned public TsChevie output. The generator checks the Sp cases in its
  `test/fixtures/oracles/classical-sp.json` fixture, which identifies
  Chevie.jl revision `a0a6890387c924be4e12cf6857c9ede87456be10` under MIT.

## Symplectic similitudes in odd characteristic

- The GSp construction follows the `csp` root datum in the pinned TsChevie
  `src/rootdata/SplitRootData.ts` and the central torus reduction in
  `src/unipotent/green/CentralTorusQuotient.ts`. Series selection and
  component generator order follow `classicalSpringerData` and
  `componentBasis` in `src/unipotent/classical/springer/ClassicalSpringer.ts`.
- Character restrictions use the odd-characteristic principal series
  and family Fourier transform described above for Sp, applied to the
  rational GSp classes.
- `gsp-green.json` and `gsp-unipotent.json` in `tests/Chevie.Tests/Fixtures`
  record the public TsChevie Green and character tables. The generator
  cross-checks the `csp` cases in the same
  MIT-licensed Chevie.jl `classical-sp.json` reference cited above.

## Adjoint PSp in odd characteristic

- The `psp` datum follows the pinned TsChevie `src/rootdata/SplitRootData.ts`.
  Its Green convention appears in `docs/green-values.md` and
  `test/classical-values.test.ts`. The distinction between rational
  adjoint points and the finite image of Sp follows
  `docs/unipotent-mixed-values.md` and `docs/symplectic-character-formulas.md`.
- The central quotient and Springer construction use the same sources as
  GSp above. The character restrictions use the same family Fourier
  transform. The generator verifies both `gsp-green.json` and
  `gsp-unipotent.json` against the adjoint TsChevie output and the
  `psp` cases in the MIT-licensed Chevie.jl `classical-sp.json` reference.

## Symplectic Green functions and unipotent character values in characteristic two

- The XSP(4,2) symbols, active intervals and marked partitions follow
  `src/unipotent/classical/springer/{ClassicalSpringer,ClassicalClassParameters}.ts`
  at the pinned TsChevie revision. The normalization follows
  `src/unipotent/green/SpringerGreen.ts`. These use the conventions of
  Chevie.jl `src/Symbols.jl`, `src/Ucl.jl` and `src/tbl/weylbc.jl`.
- The correspondence between Springer series and odd-defect character
  symbols follows `src/unipotent/classical/ClassicalBCData.ts`. The
  restrictions use the series normalization and family Fourier transform
  in `ClassicalFamily.ts` and `characters/ClassicalSymbols.ts`, following
  the Chevie.jl `src/Symbols.jl` and `src/Families.jl` conventions.
- The characteristic-two GSp tables use the `csp` datum described above.
  In `ClassicalSpringer.ts`, `classicalSpringerData` retains every local
  system for both Sp and GSp in characteristic two. The same series
  indices in `ClassicalBCData.ts` select the almost characters for the
  Fourier transform in both groups.
- The adjoint tables use the `psp` datum. The identification of Sp and
  PGSp on rational points in characteristic two follows TsChevie
  `docs/unipotent-mixed-values.md`. Both groups use the same Springer
  series and family Fourier transform.
- `sp-green-p2.json` and `sp-unipotent-p2.json` in `tests/Chevie.Tests/Fixtures`
  record the shared Sp, GSp and PGSp tables in characteristic two. The
  generator compares the public TsChevie tables for all three root data
  and checks the corresponding `sp`, `csp` and `psp` cases
  in `test/fixtures/oracles/classical-characteristic-two.json` from
  Chevie.jl revision `a0a6890387c924be4e12cf6857c9ede87456be10`.
  The [MIT notice](LICENSES/Chevie.jl.txt) covers Jean Michel and
  contributors (2025). The upstream credits also include Jean Michel
  and Goetz Pfeiffer (1994–2012) and Jean Michel, Frank Luebeck and
  Goetz Pfeiffer (1994–2001).

## Odd-dimensional special orthogonal tables in odd characteristic

- The XSP(2,0) symbols, Jordan partitions and ordered component characters
  follow the pinned TsChevie `src/unipotent/classical/springer/ClassicalSpringer.ts`
  and `ClassicalClassParameters.ts`. The relative Weyl groups and Green
  normalization use the same B/C and Green sources listed above for Sp.
  The partition inversion also credits Jean Michel, Frank Lübeck and
  Goetz Pfeiffer (1994–2001).
- The odd-defect symbols, restriction to the principal Springer series
  and family Fourier transform follow TsChevie’s `ClassicalBCData.ts`,
  `ClassicalFamily.ts` and `characters/ClassicalSymbols.ts` under
  `src/unipotent/classical/`. These use the same Chevie.jl symbol and
  family conventions cited above for Sp.
- `so-odd-green.json` and `so-odd-unipotent.json` in `tests/Chevie.Tests/Fixtures`
  record the public TsChevie `so` tables. The generator checks them against the odd-dimensional
  `pso` cases of Chevie.jl in TsChevie’s `test/fixtures/oracles/classical-bc.json`
  (revision `00aacd4d90da277a3ea1567802c254d94c052cc9`) and
  `classical-bc-higher.json` (revision `a0a6890387c924be4e12cf6857c9ede87456be10`).
  These carry the [MIT notice](LICENSES/Chevie.jl.txt) for Jean Michel
  and contributors (2025) and credit Jean Michel and Goetz Pfeiffer
  (1994–2012) for the B/C source.

## Odd-dimensional Spin tables in odd characteristic

- The component cover and faithful partition correspondence follow
  G. Lusztig, *Character sheaves on disconnected groups, II*, §§14.1–14.5,
  as implemented in the pinned TsChevie `src/unipotent/classical/`
  sources `isogeny/{SpinBComponents,CliffordComponents,SpinValues}.ts`
  and `springer/SpinSpringer.ts`. The quotient uses the type B
  correspondence cited above. Spin(3) uses the Sp(2) conventions.
- The character restrictions use the principal series and symbol transform
  of the odd-dimensional SO tables above. Pullback along the component
  class map follows TsChevie’s `isogeny/SpinValues.ts`.
- `spin-odd-green.json` and `spin-odd-unipotent.json` in
  `tests/Chevie.Tests/Fixtures` record the public TsChevie `spin` tables.
  The generator compares odd dimensions 5 through
  15 with the aligned Chevie.jl coefficients in TsChevie’s
  `test/fixtures/oracles/spin-b-values.json` (Chevie.jl revision
  `a0a6890387c924be4e12cf6857c9ede87456be10`). The B/C conventions credit
  Jean Michel and Goetz Pfeiffer (1994–2012). See the
  [MIT notice](LICENSES/Chevie.jl.txt) for Jean Michel and contributors (2025).

## Odd-dimensional special orthogonal tables in characteristic two

- The shared XSP(4,2) correspondence for types B and C and the marked
  partitions of the symplectic polar quotient follow the pinned TsChevie
  `src/unipotent/classical/springer/ClassicalSpringer.ts` and
  `ClassicalClassParameters.ts`. The Green calculation uses the same
  B/C sources cited above for Sp.
- The character calculation follows TsChevie’s `ClassicalBCData.ts` and
  `ClassicalFamily.ts`. The series of defect d contributes to symbols of
  defect |2d − 1|, using the same family Fourier transform as Sp.
- The generator verifies the type B Green labels, character symbols and
  shared entries of `sp-green-p2.json` and `sp-unipotent-p2.json` against
  the public TsChevie `so` tables. It also checks
  the odd-dimensional `so` cases in `test/fixtures/oracles/classical-characteristic-two.json`
  from Chevie.jl revision `a0a6890387c924be4e12cf6857c9ede87456be10`
  under the [MIT notice](LICENSES/Chevie.jl.txt) cited above.

## Split even-dimensional special orthogonal tables in odd characteristic

- The even signed Weyl group characters, split cycle indices and generalized
  Springer correspondence follow the pinned MIT-licensed TsChevie sources
  `src/unipotent/type-d/{EvenSignedCharacters,TypeDSpringer,TypeDData}.ts`,
  `classical/characters/ClassicalSymbols.ts` and the classical Springer
  sources cited above. The type D formulas follow Chevie.jl `Symbols.jl`
  and `tbl/weyld.jl` (Jean Michel, Frank Luebeck and Goetz Pfeiffer, 1994–2001).
- The defect-zero constituents and higher-defect character rows use
  `typeDSymbols`, `symbolFamilyData` and `classicalFourier` in TsChevie’s
  `src/unipotent/classical/characters/ClassicalSymbols.ts`, with the
  principal series selection in `src/unipotent/type-d/TypeDData.ts`.
  The symbol families follow Chevie.jl `Symbols.jl` and `Families.jl`.
- `so-plus-green.json` and `so-plus-unipotent.json` in
  `tests/Chevie.Tests/Fixtures` record the public
  TsChevie `so` tables, including the A₁ × A₁ and A₃ label conventions.
  The generator checks dimensions 8, 10 and 12 against the Chevie.jl
  reference in TsChevie’s `test/fixtures/oracles/split-so-values.json`,
  revision `a0a6890387c924be4e12cf6857c9ede87456be10`.
  See the [MIT notice](LICENSES/Chevie.jl.txt) for Jean Michel and
  contributors (2025).

## Split even-dimensional special orthogonal tables in characteristic two

- The XSP(4,0) correspondence, component characters and epsilon markings
  follow the pinned TsChevie `src/unipotent/type-d/{TypeDSpringer,TypeDData}.ts`
  and `src/unipotent/classical/springer/{ClassicalSpringer,ClassicalClassParameters}.ts`.
  The product order in dimension four follows `type-d/so4/SO4Data.ts`.
  These sources credit Jean Michel, Frank Luebeck and Goetz Pfeiffer
  (1994–2001) for the type D conventions in Chevie.jl.
- The ordering of the Springer series and the split character constituents
  follows `src/unipotent/type-d/TypeDData.ts` and
  `src/unipotent/classical/characters/ClassicalSymbols.ts`.
- `so-plus-green-p2.json` and `so-plus-unipotent-p2.json` record the public
  TsChevie `so` tables.
  The generator also checks the even-dimensional `so` cases in
  `test/fixtures/oracles/classical-characteristic-two.json` from Chevie.jl
  revision `a0a6890387c924be4e12cf6857c9ede87456be10` under the
  [MIT notice](LICENSES/Chevie.jl.txt) for Jean Michel and contributors (2025).

## Nonsplit even-dimensional special orthogonal tables in odd characteristic

- Preferred Weyl extensions, signed cycle order and the action on the
  degree-n invariant follow the pinned TsChevie sources
  `src/unipotent/type-d/{TwistedDCharacters,TypeDData,TypeDSpringer}.ts`.
  These use the type D sources above and Chevie.jl `tbl/weyl2d.jl`
  (Frank Luebeck, 1994–2001).
- The character symbols and Fourier pairing follow TsChevie’s
  `src/unipotent/type-d/TwistedDSymbols.ts` and Chevie.jl `tbl/weyl2d.jl`.
  In odd characteristic, the preferred defect-zero extensions supply
  the contributing columns of the transposed Fourier matrix.
- `so-minus-green.json` and `so-minus-unipotent.json` in
  `tests/Chevie.Tests/Fixtures` record the public TsChevie `so-` tables.
  The generator checks dimensions 8, 10 and
  12 against the odd-characteristic SO⁻ cases of Chevie.jl in TsChevie’s
  `test/fixtures/oracles/twisted-d-values.json`, revision
  `a0a6890387c924be4e12cf6857c9ede87456be10`.
  See the [MIT notice](LICENSES/Chevie.jl.txt) for Jean Michel and
  contributors (2025).

## Reviewed references

- [GAP3/CHEVIE](https://github.com/jmichel7/gap3-jm) revision
  `64365f30757f5374c86511b377d7d98eb15c1e02` provides external mathematical
  checks only. Its `doc/copyrigh.tex` permits non-commercial redistribution
  subject to further terms. CHEVIE files carry additional institutional and
  author notices. These terms do not establish MIT redistribution rights.
  This project excludes GAP3 source, tables, binaries and generated fixtures.
- [Chevie.jl](https://github.com/jmichel7/Chevie.jl) revision
  `00aacd4d90da277a3ea1567802c254d94c052cc9` is MIT licensed (copyright
  2025 Jean Michel and contributors).
  The external `rootdata-v1` comparison uses this revision for finite
  Coxeter Cartan matrices, roots, reflection degrees and generator
  permutations. The reference output stays external. The C# Coxeter code
  and Julia comparison driver are independently written.

## Third-party contributions

For each new source, table or fixture, document the upstream revision,
file and applicable license or rights grant. Preserve copyright and full
license notices, including those of separately licensed dependencies.
Use an independent implementation if the terms of reuse are unclear.

## References

- Jean Michel, *The development version of the CHEVIE package of
  GAP3*, Journal of Algebra 435 (2015), 308–336.
- Geck, Hiss, Lübeck, Malle, Pfeiffer,
  *CHEVIE — a system for computing and processing generic character tables*,
  AAECC 7 (1996), 175–210.
