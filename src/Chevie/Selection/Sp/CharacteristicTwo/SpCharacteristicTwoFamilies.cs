using System.Numerics;

namespace Chevie;

/// <summary>An ordinary Sp character family in characteristic two, with one positive dual fixed symbol.</summary>
/// <remarks>Free determinant starts lie in full disjoint reciprocal orbits of odd moduli q^d−sign.
/// There is no negative fixed symbol, quadratic isolated parameter or multiplier coordinate.</remarks>
public sealed class SpCharacteristicTwoCharacterFamily : ReciprocalFamily
{
    private readonly Lazy<LaurentPolynomial> degree;
    /// <summary>Dual +1 unipotent symbol, including the rank-zero symbol.</summary>
    public ReciprocalSymbol PositiveSymbol { get; }
    /// <summary>Free determinant names and their exact odd moduli.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Positive generic degree, independent of the selected class.</summary>
    public LaurentPolynomial Degree => degree.Value;

    internal SpCharacteristicTwoCharacterFamily(FamilyIdentity identity, int index, int rank, ReciprocalRow row)
        : base(identity.Id("character", index, LabelOf(row)), LabelOf(row), row.Profile)
    {
        PositiveSymbol = row.Positive;
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.Modulus)).ToArray());
        degree = new(() => JordanDegree.Symplectic(rank, row.Positive, null,
            Orbits.Select(o => new SpCharacterFactor(o.Name, o.Degree, o.Sign, o.Partition.ToArray())).ToArray(),
            individual: true));
    }

    // Counts and ownership are checked by the caller. A GSp snapshot may have
    // one trailing omega coordinate, which is independent of these free orbits.
    internal void ValidateDeterminants(BigInteger q, IReadOnlyList<BigInteger> digits) =>
        ValidateOrbits(q, Orbits.Select((o, i) =>
            new Rational(digits[i], BigInteger.Pow(q, o.Degree) - o.Sign)).ToArray());

    private static string LabelOf(ReciprocalRow row) => string.Join(' ',
        new[] { ReciprocalLabels.Symbol(row.Positive), row.Profile.NativeShape }.Where(s => s.Length != 0));
}

/// <summary>A characteristic-two Sp class family with its unique-root epsilon and rational marking.</summary>
public sealed class SpCharacteristicTwoClassFamily : ReciprocalFamily
{
    /// <summary>Supplied-class metadata in native characteristic-two order.</summary>
    public SpCharacteristicTwoJordanClass Class { get; }
    /// <summary>Case-sensitive eigenvalue names and containing degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Formal summands x and x⁻¹ of each trace, in class input order.</summary>
    public IEnumerable<(SpDeterminantPower Element, SpDeterminantPower Reciprocal)> TracePairs =>
        Orbits.Select(o => o.TracePair());
    /// <summary>Exact rational centralizer order of one class.</summary>
    public LaurentPolynomial CentralizerOrder => Class.CentralizerOrder;
    /// <summary>Cardinality of one rational class.</summary>
    public LaurentPolynomial ClassSize => Class.ClassSize;

    internal SpCharacteristicTwoClassFamily(FamilyIdentity identity, int index, SpCharacteristicTwoJordanClass label)
        : base(identity.Id("class", index, LabelOf(label)), LabelOf(label), label.Profile)
    {
        Class = label;
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.FieldDegree)).ToArray());
    }

    private static string LabelOf(SpCharacteristicTwoJordanClass label) => string.Join(' ',
        new[] { label.SelfDual is { } b ? "unique " + b.UnipotentLabel : "", label.Profile.NativeShape }
            .Where(s => s.Length != 0));
}
