namespace Chevie;

/// <summary>A proper even-SO ordinary dual family before choosing free character exponents.</summary>
/// <remarks>The fixed symbols retain native row indices. The global frame and constituent
/// marks distinguish embeddings and disconnected-series constituents.</remarks>
public sealed class SOEvenCharacterFamily : ReciprocalFamily
{
    private static readonly ReciprocalSymbol EmptySymbol = new(0, 0, [], []);
    private readonly Lazy<LaurentPolynomial> degree;
    private readonly Lazy<IReadOnlyList<SOEvenFourierTerm>> expansion;

    /// <summary>Vector dimension of the ambient SO group.</summary>
    public int Dimension { get; }
    /// <summary>Ambient Witt sign +1 or −1.</summary>
    public int WittSign { get; }
    /// <summary>Native unipotent row on the positive dual factor, when occupied.</summary>
    public SOEvenFixedCharacter? Positive { get; }
    /// <summary>Native unipotent row on the negative dual factor, when occupied.</summary>
    public SOEvenFixedCharacter? Negative { get; }
    /// <summary>Positive beta sets, including the empty symbol at rank zero.</summary>
    public ReciprocalSymbol PositiveSymbol => Positive?.Symbol ?? EmptySymbol;
    /// <summary>Negative beta sets, including the empty symbol at rank zero.</summary>
    public ReciprocalSymbol NegativeSymbol => Negative?.Symbol ?? EmptySymbol;
    /// <summary>Selected frame when both fixed symbols are degenerate, otherwise null.</summary>
    public SOOrientation? Orientation { get; }
    /// <summary>0 for + or 1 for − when both fixed symbols are nondegenerate, otherwise null.</summary>
    public int? Constituent { get; }
    /// <summary>Whether the normalized single-negative chart carries a spinor twist.</summary>
    public bool SpinorTwist => Positive == null && Negative != null;
    /// <summary>Free signed factors in determinant input order.</summary>
    public IReadOnlyList<SpCharacterFactor> Factors { get; }
    /// <summary>Order of the dual centralizer component group, two when both fixed spaces occur.</summary>
    public int ComponentGroupOrder => Positive != null && Negative != null ? 2 : 1;
    /// <summary>Stabilizer index dividing the connected Jordan degree.</summary>
    public int ConnectedLabelStabilizerOrder => Constituent == null ? 1 : 2;
    /// <summary>Global Lusztig induction sign before local Green and spinor corrections.</summary>
    public int InductionSign { get; }
    /// <summary>Positive generic ordinary degree in q.</summary>
    public LaurentPolynomial Degree => degree.Value;
    /// <summary>Normalized rational Fourier/Jordan terms, including nonuniform localized columns.</summary>
    /// <remarks>These terms prepare class evaluation. They do not yet apply local class traces or exact character phases.</remarks>
    public IReadOnlyList<SOEvenFourierTerm> Expansion => expansion.Value;

    internal SOEvenCharacterFamily(int dimension, int witt, string id, string label, ReciprocalProfile profile,
        SOEvenFixedCharacter? positive, SOEvenFixedCharacter? negative, SOOrientation? orientation, int? constituent,
        int maximumTerms) : base(id, label, profile)
    {
        (Dimension, WittSign, Positive, Negative, Orientation, Constituent) =
            (dimension, witt, positive, negative, orientation, constituent);
        Factors = Array.AsReadOnly(Orbits.Select(o => new SpCharacterFactor(o.Name, o.Degree, o.Sign, o.Partition.ToArray())).ToArray());
        var first = positive ?? negative;
        var second = positive == null ? null : negative;
        var fixedRank = (first?.Rank ?? 0) + (second?.Rank ?? 0) -
            ((first?.WittSign == -1) != (second?.WittSign == -1) ? 1 : 0);
        var leviRank = fixedRank + Factors.Sum(f => f.Sign == 1 ? f.Multiplicity : f.Multiplicity / 2);
        InductionSign = (dimension / 2 - (witt == -1 ? 1 : 0) - leviRank) % 2 == 0 ? 1 : -1;
        degree = new(ComputeDegree);
        expansion = new(() => SOEvenJordanExpansion.Expand(this, maximumTerms));
    }

    private LaurentPolynomial ComputeDegree()
    {
        var q = LaurentPolynomial.Variable;
        var order = OrthogonalBlockChoice.FactorOrder(Dimension / 2, WittSign);
        var numerator = order * q.Pow(-order.Valuation);
        var denominator = LaurentPolynomial.One;
        foreach (var core in new[] { Positive, Negative }.OfType<SOEvenFixedCharacter>())
        {
            var local = OrthogonalBlockChoice.FactorOrder(core.Rank, core.WittSign);
            denominator *= local * q.Pow(-local.Valuation);
            numerator *= core.Degree;
        }
        foreach (var f in Factors)
        {
            numerator *= TypeACharacterExpansion.CharacterDegree(f.Multiplicity, f.Sign == -1,
                [(1, f.Partition)]).Substitute(q.Pow(f.Degree));
            for (var i = 1; i <= f.Multiplicity; i++)
                denominator *= q.Pow(checked(f.Degree * i)) - SpTorusPoints.ReturnSign(f.Sign, i);
        }
        return numerator.DivideExact(denominator) * new Rational(1, ConnectedLabelStabilizerOrder);
    }
}
