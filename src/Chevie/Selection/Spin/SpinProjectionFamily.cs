using System.Numerics;

namespace Chevie;

/// <summary>A proper vector class with the signed coordinates needed to realize its free primaries.</summary>
public sealed class SpinProjectionFamily
{
    /// <summary>Stable projection ID, distinct from the IDs of the underlying orbit profiles.</summary>
    public string Id { get; }
    /// <summary>Ordered four-element orbit family with exact multiplicity and capacities.</summary>
    public SpinOrbitFamily Orbits { get; }
    /// <summary>Signed vector projection in the selected proper frame.</summary>
    public SpinVectorClass Projection { get; }
    /// <summary>One name and negation flag for each free primary in projection order.
    /// The name i denotes the distinguished order-four pair.</summary>
    public IReadOnlyList<(string Name, bool Negated)> FreeParameters { get; }
    /// <summary>Whether the distinguished pair with eigenvalue square −1 occurs.</summary>
    public bool HasOrderFour => Orbits.OppositeSize > 0;
    /// <summary>Number of plane reversals modulo four for a matched proper projection,
    /// or null when no rational volume comparison fixes this projection.</summary>
    public int? ReversalResidue { get; }

    internal SpinProjectionFamily(string prefix, int index, SpinOrbitFamily orbits, SpinVectorClass projection,
        IReadOnlyList<(string Name, bool Negated)> parameters, int? reversal)
    {
        (Orbits, Projection, FreeParameters, ReversalResidue) = (orbits, projection, parameters, reversal);
        var frame = projection.Orientation.ToString().ToLowerInvariant();
        var fixedLabels = FixedLabels(projection);
        if (HasOrderFour)
        {
            var opposite = projection.Primary.OfType<SpinFreePrimary>().First();
            fixedLabels = fixedLabels.Prepend($"i[{Parts(opposite.Partition)}]");
        }
        var key = string.Join(' ', fixedLabels.Append(frame));
        Id = prefix + FormattableString.Invariant($"{index}/{Uri.EscapeDataString(key)}/{orbits.Id}");
    }

    private static string Parts(IReadOnlyList<int> p) => PartitionLabels.Cycles(p.ToArray());

    internal static IEnumerable<string> FixedLabels(SpinVectorClass projection) =>
        projection.Primary.OfType<SpinFixedPrimary>().Select(b =>
            FormattableString.Invariant($"{b.Eigenvalue}:[{Parts(b.Partition)}]({Parts(b.Signs)})"));

    /// <summary>Checks the canonical starts and expands them in signed primary order.</summary>
    /// <param name="fieldSize">Odd prime power in the catalog branch, characteristic at most 2⁵³ − 1.</param>
    /// <param name="residues">One increasing residue per free four-element set within each pool.
    /// The order-four pair has no independent residue.</param>
    public SpinVectorRepresentative Representative(BigInteger fieldSize, IReadOnlyList<BigInteger> residues)
    {
        var starts = Orbits.Representative(fieldSize, residues);
        return Resolve(starts, out _);
    }

    internal Dictionary<string, Rational> Eigenvalues(SpinOrbitRepresentative starts)
    {
        var phases = Orbits.Coordinates.Select((c, i) => (c.Name, Phase: starts.Phases[i]))
            .ToDictionary(p => p.Name, p => p.Phase);
        if (HasOrderFour) phases["i"] = new Rational(1, 4);
        return phases;
    }

    internal SpinVectorRepresentative Resolve(SpinOrbitRepresentative starts, out Dictionary<string, Rational> values)
    {
        var phases = Eigenvalues(starts);
        var free = FreeParameters.Select(p => p.Negated ? phases[p.Name] + new Rational(1, 2) : phases[p.Name]);
        values = phases;
        return new(Projection, starts.FieldSize, free.ToArray(), starts);
    }
}
