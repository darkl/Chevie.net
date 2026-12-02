# Provenance and publication boundary

The existing MIT license and Elad Zelingher copyright are preserved unchanged.
The C# implementation, tests, and build scripts in this milestone are newly
written from mathematical definitions. No reference source, generated table,
fixture collection, or upstream binary is redistributed in this repository or
package. Small mathematical identities and invariants are used for tests.

## Reviewed references

- Private `coxeter-ts`, revision `8fa3445f34c594f1db74fa43669b6c6f18e56a43`:
  no root license. Elad authorized reuse of his own port in these repositories;
  that authorization is not treated as permission to relicense third-party work.
- `PyCoxEx/chv1r6180.py` in that reference: copyright 2011–2014 Meinolf Geck;
  explicitly GPL-3.0-or-later. Used only as an external behavior oracle. No code
  or fixtures are transplanted into this MIT implementation.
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

## Before future public pushes

Review each new source, table, or fixture for provenance. Record an explicit
license or rights grant for third-party material and retain required notices.
Elad's permission does not clear GPL or non-commercial third-party material.
Continue independent implementations when transplant rights remain unresolved.

CHEVIE citations: Jean Michel, *The development version of the CHEVIE package of
GAP3*, Journal of Algebra 435 (2015), 308–336; Geck, Hiss, Lübeck, Malle, Pfeiffer,
*CHEVIE — a system for computing and processing generic character tables*,
AAECC 7 (1996), 175–210.
