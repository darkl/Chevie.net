namespace Chevie;

/// <summary>The general or special orthogonal similitude name in odd vector dimension.</summary>
/// <remarks>Both scalar-times-SO charts define the same rational group in odd dimension;
/// native GO and GSO selector identities remain distinct.</remarks>
public enum OddOrthogonalSimilitudeKind
{
    /// <summary>The general orthogonal similitude group GO.</summary>
    General,
    /// <summary>The special orthogonal similitude group GSO.</summary>
    Special
}

/// <summary>An ordinary SO Jordan family with an independent actual-scalar character.</summary>
public sealed class GOOddCharacterFamily
{
    internal ReciprocalCharacterFamily Orthogonal { get; }
    internal int Rank { get; }
    internal IReadOnlyList<SpCharacterFactor> Factors { get; }
    private readonly Lazy<LaurentPolynomial> degree;
    /// <summary>Native group, rank, residue and character identity.</summary>
    public string Id { get; }
    /// <summary>Native ordered fixed symbols and signed primary shapes.</summary>
    public string Label => Orthogonal.Label;
    /// <summary>Positive fixed dual symplectic symbol.</summary>
    public ReciprocalSymbol PositiveSymbol => Orthogonal.Positive;
    /// <summary>Negative fixed dual symplectic symbol when present.</summary>
    public ReciprocalSymbol? NegativeSymbol => Orthogonal.Negative;
    /// <summary>Free signed GL/GU dual orbits, before the scalar character.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Orthogonal.Orbits;
    /// <summary>Free determinant moduli followed by scalar, of modulus q−1.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Exact multiplicity over all independent scalar characters.</summary>
    public LaurentPolynomial Multiplicity => (LaurentPolynomial.Variable - 1) * Orthogonal.Multiplicity;
    /// <summary>SO degree, independent of the scalar character.</summary>
    public LaurentPolynomial Degree => degree.Value;
    /// <summary>Full disjoint reciprocal-orbit capacity conditions on the SO factors.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Orthogonal.Capacities;
    internal GOOddCharacterFamily(FamilyIdentity identity, int index, int rank, ReciprocalCharacterFamily orthogonal)
    {
        (Orthogonal, Rank) = (orthogonal, rank); Id = identity.Id("character", index, orthogonal.Label);
        Factors = Array.AsReadOnly(Orbits.Select(o => new SpCharacterFactor(o.Name, o.Degree, o.Sign, o.Partition.ToArray())).ToArray());
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.Modulus)).Append(("scalar", LaurentPolynomial.Variable - 1)).ToArray());
        degree = new(() => JordanDegree.OddOrthogonal(rank, PositiveSymbol, NegativeSymbol, Factors));
    }
}

/// <summary>A scalar-times-SO class family retaining every native rational fixed-space mark.</summary>
public sealed class GOOddClassFamily
{
    /// <summary>Native group, residue and class identity.</summary>
    public string Id { get; }
    /// <summary>Normalized SO label and signed primary shapes.</summary>
    public string Label { get; }
    /// <summary>Supplied scalar-chart Jordan profile.</summary>
    public GOOddJordanClass Class { get; }
    /// <summary>Free SO eigenvalue orbits of h, before the scalar c.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits { get; }
    /// <summary>Rational fixed spaces, including discriminant and Witt marks.</summary>
    public IReadOnlyList<ReciprocalBlock> Blocks { get; }
    /// <summary>SO eigenvalue inputs followed by c in the base field.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Class.Inputs;
    /// <summary>Class multiplicity including q−1 scalar values.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity;
    /// <summary>Full similitude centralizer order.</summary>
    public LaurentPolynomial CentralizerOrder => Class.CentralizerOrder;
    /// <summary>Cardinality of one rational class.</summary>
    public LaurentPolynomial ClassSize => Class.ClassSize;
    /// <summary>Trace orbit capacity conditions of h.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Class.OrbitCapacities;
    internal GOOddClassFamily(FamilyIdentity identity, int index, ReciprocalClassFamily orthogonal)
    {
        Id = identity.Id("class", index, orthogonal.Label); Label = orthogonal.Label;
        Class = new(orthogonal.OddClass!.Value); Orbits = orthogonal.Orbits; Blocks = orthogonal.Blocks;
    }
}
