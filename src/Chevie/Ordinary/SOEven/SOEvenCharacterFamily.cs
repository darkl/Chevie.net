namespace Chevie;

/// <summary>A proper even-SO ordinary dual family before choosing free character exponents.</summary>
/// <remarks>The fixed symbols retain native row indices. The global frame and constituent
/// marks distinguish embeddings and disconnected-series constituents.</remarks>
public sealed class SOEvenCharacterFamily : ReciprocalFamily
{
    private static readonly ReciprocalSymbol EmptySymbol = new(0, 0, [], []);
    private readonly Lazy<LaurentPolynomial> degree;
    // Quotient selectors insert the determinant parities after the symbols
    // and primaries, before the frame, constituent and Clifford suffixes.
    internal int PrimaryLabelLength { get; }
    private readonly Lazy<IReadOnlyList<SOEvenFourierTerm>> expansion;
    private readonly int expansionLimit;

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
    /// <remarks>SOEvenCharacterExpression applies the local class traces and exact character phases to these columns.</remarks>
    public IReadOnlyList<SOEvenFourierTerm> Expansion => expansion.Value;

    internal SOEvenCharacterFamily(int dimension, int witt, string id, string label, int primaryLabelLength, ReciprocalProfile profile,
        SOEvenFixedCharacter? positive, SOEvenFixedCharacter? negative, SOOrientation? orientation, int? constituent,
        int maximumTerms) : base(id, label, profile)
    {
        PrimaryLabelLength = primaryLabelLength;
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
        expansionLimit = maximumTerms;
        expansion = new(() => SOEvenJordanExpansion.Expand(this, expansionLimit));
    }

    // An explicit budget may differ from the catalog default. A failed
    // low-budget expansion must leave the default lazy expansion usable.
    internal IReadOnlyList<SOEvenFourierTerm> ExpansionFor(int limit) =>
        limit == expansionLimit ? Expansion : SOEvenJordanExpansion.Expand(this, limit);

    // Opposite frames are consecutive in the native SO stream and share
    // both fixed symbols and the same ordered reciprocal profile.
    internal bool IsFramePairWith(SOEvenCharacterFamily next) =>
        Orientation == SOOrientation.Even && next.Orientation == SOOrientation.Odd &&
        ReferenceEquals(Positive, next.Positive) && ReferenceEquals(Negative, next.Negative) &&
        ReferenceEquals(Orbits, next.Orbits);

    private LaurentPolynomial ComputeDegree()
    {
        var cores = new[] { Positive, Negative }.OfType<SOEvenFixedCharacter>()
            .Select(core => (OrthogonalBlockChoice.FactorOrder(core.Rank, core.WittSign), core.Degree));
        return JordanDegree.Compute(OrthogonalBlockChoice.FactorOrder(Dimension / 2, WittSign),
            cores, Factors, ConnectedLabelStabilizerOrder);
    }
}
