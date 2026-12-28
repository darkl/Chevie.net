using System.Numerics;
using System.Text.Json;

namespace Chevie;

// Decorated scalar negation in ProjectiveSymplecticJordanData.ts and MixedSpectrum.ts (MIT).
internal static class SymplecticScalarAction
{
    internal static (bool Canonical, bool SelfDualFixed) Profile(
        IEnumerable<(int Root, int Rank, string Label)> first,
        IEnumerable<(int Root, int Rank, string Label)> second)
    {
        var comparison = StringComparer.Ordinal.Compare(Key(first), Key(second));
        return (comparison <= 0, comparison == 0);

        static string Key(IEnumerable<(int Root, int Rank, string Label)> blocks) =>
            JsonSerializer.Serialize(blocks.Select(b => new object[] { b.Root, b.Rank, b.Label }));
    }

    internal static (bool Canonical, bool SelfDualFixed) Profile(SpJordanClass lift)
    {
        var blocks = lift.SelfDual.Select(b => (Root: b.Root == 1 ? 0 : 1, b.Rank, Label: b.UnipotentLabel)).ToArray();
        return Profile(blocks, blocks.Select(b => (Root: 1 - b.Root, b.Rank, b.Label)).OrderBy(b => b.Root));
    }

    internal static void Validate(IEnumerable<(Rational Phase, IReadOnlyList<int> Partition)> spectrum,
        bool selfDualFixed, int scalarOrder, string parameter)
    {
        var points = new Dictionary<Rational, IReadOnlyList<int>>();
        foreach (var (phase, partition) in spectrum) points.Add(TypeAClassPhases.ModuloOne(phase), partition);
        var fixedSpectrum = selfDualFixed && points.All(p =>
            points.TryGetValue(TypeAClassPhases.ModuloOne(p.Key + new Rational(1, 2)), out var partner) &&
            partner.SequenceEqual(p.Value));
        if ((fixedSpectrum ? 2 : 1) != scalarOrder)
            throw new ArgumentException("The marked Jordan class has a different scalar stabilizer.", parameter);
    }

    internal static void Validate(PSpClassFamily column, BigInteger q, IReadOnlyDictionary<string, Rational> values)
    {
        Validate(Spectrum(), column.SelfDualFixed, column.ScalarOrder, nameof(values));

        IEnumerable<(Rational, IReadOnlyList<int>)> Spectrum()
        {
            foreach (var (name, block) in column.Lift.Primary)
                for (var j = 0; j < block.Degree; j++)
                {
                    var phase = values[name] * BigInteger.Pow(q, j);
                    yield return (phase, block.Partition);
                    yield return (-phase, block.Partition);
                }
            foreach (var b in column.Lift.SelfDual)
                yield return (b.Root == 1 ? Rational.Zero : new Rational(1, 2), b.Partition);
        }
    }
}
