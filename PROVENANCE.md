# Provenance and publication boundary

The existing MIT license and Elad Zelingher copyright are preserved unchanged.
The arithmetic and Coxeter foundations were written from mathematical
definitions. The GL and GU implementations and test data have the following
additional sources.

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
  and `type-a-higher.json` at the Julia revision below. Chevie.jl's MIT notice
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
  both against
  `test/fixtures/oracles/unitary-values.json` from the pinned TsChevie tree.
  That fixture identifies Chevie.jl revision
  `a0a6890387c924be4e12cf6857c9ede87456be10` and additionally credits
  Jean Michel & Goetz Pfeiffer (C) 1994–2012 under the same MIT license.

## Symplectic Green functions in odd characteristic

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
- `tests/Chevie.Tests/Fixtures/sp-green.json` records the pinned public
  TsChevie API output. The generator checks the Sp cases in its
  `test/fixtures/oracles/classical-sp.json` fixture, which identifies
  Chevie.jl revision `a0a6890387c924be4e12cf6857c9ede87456be10` under MIT.

## Reviewed references

- [GAP3/CHEVIE](https://github.com/jmichel7/gap3-jm), revision
  `64365f30757f5374c86511b377d7d98eb15c1e02`: the distribution's
  `doc/copyrigh.tex` permits non-commercial redistribution with further terms;
  CHEVIE files contain separate institutional/author notices. Those terms do not
  establish MIT transplant rights. Used externally for mathematical checks only;
  source, tables, binaries, and generated fixture collections are excluded.
- [Chevie.jl](https://github.com/jmichel7/Chevie.jl): MIT-licensed upstream, reviewed revision
  `00aacd4d90da277a3ea1567802c254d94c052cc9` (copyright 2025 Jean Michel
  and contributors).
  Any later transplant must record the exact revision/file and preserve its
  copyright and full license, including separately licensed dependencies.
  No Julia source is copied in this milestone.
- Coxeter comparisons consume the external shared Julia `rootdata-v1` results
  at that exact upstream revision. Only finite Coxeter Cartan matrices, roots,
  reflection degrees, and generator permutations are compared. Those outputs
  remain external and are not redistributed. The C# implementations and the
  new fixed oracle driver are independently written; no tables are imported.

## Before future public pushes

Review each new source, table, or fixture for provenance. Record an explicit
license or rights grant for third-party material and retain required notices.
Continue independent implementations when transplant rights remain unresolved.

CHEVIE citations: Jean Michel, *The development version of the CHEVIE package of
GAP3*, Journal of Algebra 435 (2015), 308–336; Geck, Hiss, Lübeck, Malle, Pfeiffer,
*CHEVIE — a system for computing and processing generic character tables*,
AAECC 7 (1996), 175–210.
