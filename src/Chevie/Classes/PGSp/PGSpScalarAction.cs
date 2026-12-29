using System.Numerics;

namespace Chevie;

// ProjectiveSymplecticJordanData.ts and ProjectiveSymplecticMixedSpectrum.ts (MIT).
internal static class PGSpScalarAction
{
    internal static (bool Canonical, bool SelfDualFixed) Profile(GSpJordanClass lift)
    {
        if (lift.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare) return (true, true);
        var swapped = lift.Catalog.ClassInfo(lift.Primary.Select(p => p.Block).ToArray(),
            lift.SelfDual.Select(b => new GSpSelfDualBlock(b.Root == GSpRoot.Plus ? GSpRoot.Minus : GSpRoot.Plus, b.Basis)).ToArray());
        return SymplecticScalarAction.Profile(
            lift.SelfDual.Select(b => ((int)b.Root, b.Rank, b.UnipotentLabel)),
            swapped.SelfDual.Select(b => ((int)b.Root, b.Rank, b.UnipotentLabel)));
    }

    internal static void Validate(PGSpClassFamily column, BigInteger q, IReadOnlyDictionary<string, Rational> values)
    {
        ReciprocalScalarAction.Validate(Spectrum(), column.SelfDualFixed, column.ScalarOrder, nameof(values));

        IEnumerable<(Rational, IReadOnlyList<int>)> Spectrum()
        {
            var lift = column.Lift;
            var mu = values[lift.Catalog.Multiplier.Name!];
            foreach (var p in lift.Primary)
            {
                var phase = values[p.Name];
                for (var j = 0; j < p.Degree; j++)
                {
                    var first = phase * BigInteger.Pow(q, j);
                    yield return (first, p.Partition);
                    yield return (mu - first, p.Partition);
                }
            }
            foreach (var b in lift.SelfDual)
            {
                var phase = CharacterArguments.Phase(CharacterArguments.Root(lift.Catalog, b.Root), values, q);
                for (var j = 0; j < b.ReturnDegree; j++)
                    yield return (phase * BigInteger.Pow(q, j), b.Partition);
            }
        }
    }
}
