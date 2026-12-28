using System.Numerics;
using System.Text.Json;

namespace Chevie;

// ProjectiveSymplecticJordanData.ts and ProjectiveSymplecticMixedSpectrum.ts (MIT).
internal static class PGSpScalarAction
{
    internal static (bool Canonical, bool SelfDualFixed) Profile(GSpJordanClass lift)
    {
        if (lift.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare) return (true, true);
        var swapped = lift.Catalog.ClassInfo(lift.Primary.Select(p => p.Block).ToArray(),
            lift.SelfDual.Select(b => new GSpSelfDualBlock(b.Root == GSpRoot.Plus ? GSpRoot.Minus : GSpRoot.Plus, b.Basis)).ToArray());
        var first = Key(lift);
        var second = Key(swapped);
        var comparison = StringComparer.Ordinal.Compare(first, second);
        return (comparison <= 0, comparison == 0);

        static string Key(GSpJordanClass label) => JsonSerializer.Serialize(
            label.SelfDual.Select(b => new object[] { (int)b.Root, b.Rank, b.UnipotentLabel }));
    }

    internal static void Validate(PGSpClassFamily column, BigInteger q, IReadOnlyDictionary<string, Rational> values)
    {
        var lift = column.Lift;
        var mu = values[lift.Catalog.Multiplier.Name!];
        var points = new Dictionary<Rational, string>();
        foreach (var p in lift.Primary)
        {
            var phase = values[p.Name];
            for (var j = 0; j < p.Degree; j++)
            {
                var first = phase * BigInteger.Pow(q, j);
                Add(first, p.Partition);
                Add(mu - first, p.Partition);
            }
        }
        foreach (var b in lift.SelfDual)
        {
            var phase = CharacterArguments.Phase(CharacterArguments.Root(lift.Catalog, b.Root), values, q);
            for (var j = 0; j < b.ReturnDegree; j++) Add(phase * BigInteger.Pow(q, j), b.Partition);
        }
        var fixedSpectrum = column.SelfDualFixed && points.All(p =>
            points.TryGetValue(Mod(p.Key + new Rational(1, 2)), out var partner) && partner == p.Value);
        if ((fixedSpectrum ? 2 : 1) != column.ScalarOrder)
            throw new ArgumentException("The marked Jordan class has a different scalar stabilizer.", nameof(values));

        void Add(Rational phase, IReadOnlyList<int> partition) => points.Add(Mod(phase), string.Join(',', partition));
        static Rational Mod(Rational phase) => TypeAClassPhases.ModuloOne(phase);
    }
}
