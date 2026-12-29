using System.Numerics;

namespace Chevie;

// Negation acts on decorated eigenvalues, including the full local partition.
internal static class ReciprocalScalarAction
{
    internal static IEnumerable<(Rational Phase, IReadOnlyList<int> Partition)> Spectrum(
        IReadOnlyList<(string Orbit, SpPrimary Block)> primary, BigInteger q, IReadOnlyDictionary<string, Rational> values)
    {
        foreach (var (name, block) in primary)
            for (var j = 0; j < block.Degree; j++)
            {
                var phase = values[name] * BigInteger.Pow(q, j);
                yield return (phase, block.Partition);
                yield return (-phase, block.Partition);
            }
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
}
