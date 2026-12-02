# Provenance and publication boundary

The existing MIT license and Elad Zelingher copyright are preserved unchanged.
The C# implementation, tests, and build scripts in this milestone are newly
written from mathematical definitions. No reference source, generated table,
fixture collection, or upstream binary is redistributed in this repository or
package. Small mathematical identities and invariants are used for tests.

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
