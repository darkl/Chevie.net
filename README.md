# Chevie.Net

A new C# implementation of CHEVIE foundations. Requires the .NET 10 SDK.

```sh
bash eng/verify.sh # source tests, packed-package tests, and a package-only example
dotnet pack src/Chevie -c Release -o artifacts
# In a consuming project:
dotnet add package Chevie.Net --version 0.1.0-alpha.2 --source /absolute/path/to/artifacts
```

The package is built locally; no NuGet.org release has been published.
The CI workflow is prepared at `eng/github-actions-ci.yml`. Activating it at
`.github/workflows/ci.yml` requires a GitHub token with `workflow` scope; the
provided token cannot publish workflow files. Run `bash eng/verify.sh` locally.

```csharp
using Chevie;

var half = new Rational(1, 2);
var q = LaurentPolynomial.Variable;
Console.WriteLine(((q - 1) * (q + 1)).Evaluate(3)); // 8
var e3 = Cyclotomic.RootOfUnity(3);
Console.WriteLine(e3 + e3.Conjugate()); // -1
```

Coverage includes arbitrary precision rationals, rational polynomials and Laurent
polynomials, and cyclotomic fields (mixed conductors, inverses, conjugation, and
canonical equality). Coxeter foundations follow in dependency order. This is an early foundation, not a
complete CHEVIE port.

Credits: Elad Zelingher for the TypeScript/Python reference and authorization to
reuse his own contributions; Meinolf Geck for PyCox; Meinolf Geck, Gerhard Hiss,
Frank Lübeck, Gunter Malle, Götz Pfeiffer, and Jean Michel for CHEVIE.
See [PROVENANCE.md](PROVENANCE.md) for the reuse boundary and upstream notices.
