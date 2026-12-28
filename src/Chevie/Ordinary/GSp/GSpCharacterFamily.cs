namespace Chevie;

/// <summary>An odd-field GSp ordinary irreducible family with marked dual symbols and multiplier twists.</summary>
/// <remarks>Choose full disjoint free reciprocal orbits and an omega exponent. The inputs are
/// generators of one coupled character group: a unitary generator to the power q^d+1 is
/// omega to <see cref="MultiplierPowers"/>'s corresponding power. The degree is independent of the class.</remarks>
public sealed class GSpCharacterFamily
{
    private readonly ReciprocalSupply supply;
    private readonly Lazy<LaurentPolynomial> degree;
    private readonly IReadOnlyList<SpCharacterFactor> factors;
    internal IReadOnlyList<SpCharacterFactor> Factors => factors;

    /// <summary>Even defining dimension.</summary>
    public int Dimension { get; }
    /// <summary>Native replay ID scoped to GSp, rank, odd residue and character side.</summary>
    public string Id { get; }
    /// <summary>Native comma-separated symbol and primary-partition label.</summary>
    public string Label { get; }
    /// <summary>Dual +1 symbol, including the rank-zero symbol.</summary>
    public ReciprocalSymbol PositiveSymbol { get; }
    /// <summary>One canonical graph-orbit symbol at dual −1, or null.</summary>
    public ReciprocalSymbol? NegativeSymbol { get; }
    /// <summary>+1 for a split negative factor, −1 for a nonsplit factor, or null when absent.</summary>
    public int? NegativeWittSign { get; }
    /// <summary>True when a present negative symbol has two equal beta sets.</summary>
    public bool NegativeIsDegenerate { get; }
    /// <summary>Order one or two of the multiplier-twist stabilizer.</summary>
    /// <remarks>A nondegenerate negative symbol has stabilizer two. The two ordered Sp
    /// constituents belong to one GSp row; they are not two independent GSp families.</remarks>
    public int TwistStabilizer { get; }
    /// <summary>Free determinant orbits in k1, k2, … order, excluding the fixed negative plane.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits { get; }
    /// <summary>Relation power m for a unitary primary of size m; null for a split primary.</summary>
    public IReadOnlyList<int?> MultiplierPowers { get; }
    /// <summary>Scalar-center weights m of the free determinant coordinates, in orbit order.</summary>
    public IReadOnlyList<int> ScalarWeights { get; }
    /// <summary>Fixed contribution (r(q−1)+1−w)/2 from the negative factor, or zero.</summary>
    public LaurentPolynomial ScalarOffset { get; }
    /// <summary>Free exponent moduli followed by omega with modulus (q−1)/TwistStabilizer.</summary>
    /// <remarks>The free coordinates have moduli q^d−sign. Their unitary relations also
    /// involve omega; these are not independent cyclic direct factors.</remarks>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Finite trace-orbit pool conditions for distinct free parameters.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => supply.Capacities;
    /// <summary>Exact family size in Q[q], including multiplier twists modulo the stabilizer.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Positive generic ordinary degree in Q[q], computed without a class-value table.</summary>
    public LaurentPolynomial Degree => degree.Value;

    internal GSpCharacterFamily(int dimension, string id, string label, ReciprocalRow row)
    {
        (Dimension, Id, Label, PositiveSymbol, NegativeSymbol) = (dimension, id, label, row.Positive, row.Negative);
        Orbits = row.Profile.Orbits;
        supply = row.Profile.Supply;
        if (NegativeSymbol is { } negative)
        {
            NegativeWittSign = (negative.Upper.Count - negative.Lower.Count) % 4 == 0 ? 1 : -1;
            NegativeIsDegenerate = negative.Upper.SequenceEqual(negative.Lower);
        }
        TwistStabilizer = NegativeSymbol != null && !NegativeIsDegenerate ? 2 : 1;
        var q = LaurentPolynomial.Variable;
        ScalarOffset = NegativeSymbol is { } n ?
            new Rational(1, 2) * (n.Rank * (q - 1) + 1 - NegativeWittSign!.Value) : LaurentPolynomial.Zero;
        ScalarWeights = Array.AsReadOnly(Orbits.Select(o => o.Partition.Sum()).ToArray());
        MultiplierPowers = Array.AsReadOnly(Orbits.Select((o, i) => o.Sign == -1 ? (int?)ScalarWeights[i] : null).ToArray());
        var omegaModulus = (q - 1) * new Rational(1, TwistStabilizer);
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.Modulus)).Append(("omega", omegaModulus)).ToArray());
        Multiplicity = supply.Multiplicity.Value * omegaModulus;
        factors = Array.AsReadOnly(Orbits.Select(o => new SpCharacterFactor(o.Name, o.Degree, o.Sign, o.Partition.ToArray())).ToArray());
        degree = new(ComputeDegree);
    }

    private LaurentPolynomial ComputeDegree()
    {
        var cores = new List<(LaurentPolynomial Order, LaurentPolynomial Degree)>();
        if (PositiveSymbol.Rank != 0)
            cores.Add((SpJordanClass.GroupOrder(PositiveSymbol.Rank), JordanDegree.SymplecticResidual(PositiveSymbol)));
        if (NegativeSymbol is { } negative)
        {
            var core = new SOEvenFixedCharacter(negative.Rank, NegativeWittSign!.Value, negative.Index);
            cores.Add((OrthogonalBlockChoice.FactorOrder(core.Rank, core.WittSign), core.Degree));
        }
        // The common central torus cancels from the prime-to-p order ratio.
        return JordanDegree.Compute(SpJordanClass.GroupOrder(Dimension / 2), cores, factors);
    }
}
