using System.Numerics;

namespace Chevie;

/// <summary>A marked pair of reciprocal roots with a primary partition, away from ±1.</summary>
/// <remarks>The trace x + x⁻¹ has an irreducible polynomial of degree d. The roots over its
/// Frobenius conjugates form one orbit of size 2d under Frobenius and inversion.</remarks>
public sealed class ReciprocalOrbit
{
    private readonly SpPrimary block;

    internal ReciprocalOrbit(SpPrimary block, string name) => (this.block, Name) = (block, name);

    /// <summary>Ordered dual exponent kᵢ or class eigenvalue xᵢ.</summary>
    public string Name { get; }
    /// <summary>Exact degree d of the trace.</summary>
    public int Degree => block.Degree;
    /// <summary>+1 for a split pair over the trace field, −1 for a norm-one pair.</summary>
    public int Sign => block.Sign;
    /// <summary>Extension degree containing the marked root.</summary>
    public long FieldDegree => block.FieldDegree;
    /// <summary>Degree of the norm target in the nonsplit case, otherwise null.</summary>
    public int? NormToDegree => block.NormToDegree;
    /// <summary>Order qᵈ − sign of the cyclic group containing this mark.</summary>
    public LaurentPolynomial Modulus => LaurentPolynomial.Variable.Pow(Degree) - Sign;
    /// <summary>Primary unipotent character or Jordan block partition.</summary>
    public IReadOnlyList<int> Partition => block.Partition;

    internal (SpDeterminantPower Element, SpDeterminantPower Reciprocal) TracePair()
    {
        var x = new SpDeterminantPower(Name, FieldDegree, 0, null, null, null, false, 1);
        return (x, x with { Exponent = -1 });
    }
}

internal sealed class ReciprocalProfile(SpPrimary[] primary, char prefix)
{
    internal SpPrimary[] Primary => primary;
    internal ReciprocalSupply Supply { get; } = new(primary);
    internal IReadOnlyList<ReciprocalOrbit> Orbits { get; } = Array.AsReadOnly(primary.Select((p, i) =>
        new ReciprocalOrbit(p, OrdinaryCharacterSelector.Name(prefix, i))).ToArray());
    internal string Shape { get; } = string.Join(" ", primary.Select(p =>
        FormattableString.Invariant($"{(p.Sign == 1 ? "+" : "−")}{p.Degree}[{PartitionLabels.Cycles(p.Partition.ToArray())}]")));

    internal static IEnumerable<ReciprocalProfile> Enumerate(int rank, char prefix) =>
        PrimaryProfiles.Enumerate(rank, signed: true, static (d, s, p) => new SpPrimary(d, s, p))
            .Select(p => new ReciprocalProfile(p, prefix));
}

/// <summary>A character or class family over odd fields with distinct reciprocal orbits.</summary>
public abstract class ReciprocalFamily
{
    private readonly ReciprocalSupply supply;

    private protected ReciprocalFamily(string id, string label, ReciprocalProfile profile) =>
        (Id, Label, Orbits, supply) = (id, label, profile.Orbits, profile.Supply);

    /// <summary>Replayable identifier bound to the group, rank, side, index and label.</summary>
    public string Id { get; }
    /// <summary>Fixed-space labels followed by the signed primary shapes.</summary>
    public string Label { get; }
    /// <summary>Free coordinates in input order. Each requires a full orbit disjoint from all others.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits { get; }
    /// <summary>Existence conditions. Each available count at q must meet its required count.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities =>
        supply.Capacities;
    /// <summary>Family size in q, dividing out permutations of equally decorated orbits.</summary>
    public LaurentPolynomial Multiplicity => supply.Multiplicity.Value;

    /// <summary>Checks signed returns, full periods and disjointness without evaluating a character.</summary>
    /// <param name="fieldSize">An odd prime power.</param>
    /// <param name="phases">Rational turns in orbit order. For a dual exponent k use k/(qᵈ − sign).</param>
    /// <exception cref="ArgumentException">The field or the supplied marks violate the family conditions.</exception>
    public void ValidateOrbits(BigInteger fieldSize, IReadOnlyList<Rational> phases)
    {
        ArgumentNullException.ThrowIfNull(phases);
        ReciprocalFamilySelector.ValidateField(fieldSize);
        if (phases.Count != Orbits.Count)
            throw new ArgumentException("Supply one phase per reciprocal orbit.", nameof(phases));
        var points = new HashSet<Rational>();
        for (var i = 0; i < Orbits.Count; i++)
            SpCharacterDomain.CheckOrbit(points, fieldSize, phases[i], Orbits[i].Degree, Orbits[i].Sign, nameof(phases));
    }
}
