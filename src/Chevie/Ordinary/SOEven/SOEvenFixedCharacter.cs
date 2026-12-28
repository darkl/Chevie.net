namespace Chevie;

/// <summary>A native unipotent row on one fixed even-orthogonal dual factor.</summary>
/// <remarks>The character index uses the existing split or nonsplit unipotent-table order.
/// Equal beta sets retain their native fork row before graph-orbit marking.</remarks>
public sealed class SOEvenFixedCharacter
{
    private readonly SignedCharacters weyl = new();
    private readonly SignedBasis? basis;
    private readonly Rational[] weights = [];
    private readonly Lazy<(Rational Norm, SOEvenFourierTerm[] Terms)> projection;
    private readonly Lazy<LaurentPolynomial> degree;
    internal SpSymbolFourier Fourier { get; }
    internal int? ForkConstituent { get; }

    /// <summary>Positive rank of the fixed dual factor.</summary>
    public int Rank { get; }
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Zero-based row in the native unipotent catalog.</summary>
    public int CharacterIndex { get; }
    /// <summary>Canonical ordered beta sets used to mark the graph orbit.</summary>
    public ReciprocalSymbol Symbol { get; }
    /// <summary>Whether the two beta sets are equal.</summary>
    public bool IsDegenerate => Symbol.Upper.SequenceEqual(Symbol.Lower);
    /// <summary>Exact squared norm of the principal torus projection.</summary>
    public Rational TorusProjectionNorm => projection.Value.Norm;
    /// <summary>Whether the principal torus projection is the complete row.</summary>
    public bool IsUniform => TorusProjectionNorm == Rational.One;
    /// <summary>Generic unipotent degree in q.</summary>
    public LaurentPolynomial Degree => degree.Value;

    /// <summary>Selects the native row without constructing its full character table.</summary>
    /// <param name="rank">Positive rank, including rank-one split and nonsplit tori.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="characterIndex">Native unipotent-table index. A rank-one torus has only row zero.</param>
    public SOEvenFixedCharacter(int rank, int wittSign, int characterIndex)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        if (wittSign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(wittSign));
        ArgumentOutOfRangeException.ThrowIfNegative(characterIndex);
        (Rank, WittSign, CharacterIndex) = (rank, wittSign, characterIndex);
        int[] upper, lower;
        if (rank == 1)
        {
            if (characterIndex != 0) throw new ArgumentOutOfRangeException(nameof(characterIndex));
            (upper, lower) = wittSign == 1 ? (new[] { 1 }, new[] { 0 }) : (new[] { 0, 1 }, Array.Empty<int>());
        }
        else
        {
            basis = SignedBasis.Create(rank, weyl.Bipartitions(rank),
                wittSign == 1 ? SignedBasisKind.SplitD : SignedBasisKind.TwistedD);
            var (symbols, preferred) = BCCharacters.TypeDSymbols(basis, weyl);
            var order = rank < 4 ? EvenOrthogonalUnipotentValues.LowRankOrder(rank, wittSign == -1)
                : Enumerable.Range(0, symbols.Length).ToArray();
            if (characterIndex >= order.Length) throw new ArgumentOutOfRangeException(nameof(characterIndex));
            var index = order[characterIndex];
            var raw = symbols[index];
            ForkConstituent = raw.Constituent;
            weights = BCCharacters.FourierRow(symbols, index, preferred).Take(basis.Characters.Length).ToArray();
            upper = raw.Upper;
            lower = raw.Lower;
        }
        var compare = upper.Length.CompareTo(lower.Length);
        for (var i = upper.Length - 1; compare == 0 && i >= 0; i--) compare = upper[i].CompareTo(lower[i]);
        if (compare < 0) (upper, lower) = (lower, upper);
        Symbol = new(rank, characterIndex, upper, lower);
        Fourier = new(Symbol.Upper, Symbol.Lower);
        projection = new(Project);
        degree = new(() =>
        {
            var result = LaurentPolynomial.Zero;
            foreach (var term in projection.Value.Terms)
                result += term.Coefficient * TorusDegree(rank, wittSign, term.Cycles);
            return result;
        });
    }

    internal static LaurentPolynomial TorusDegree(int rank, int witt, IReadOnlyList<SOEvenExpansionCycle> cycles)
    {
        var q = LaurentPolynomial.Variable;
        var order = OrthogonalBlockChoice.FactorOrder(rank, witt);
        var value = order * q.Pow(-order.Valuation);
        foreach (var cycle in cycles) value = value.DivideExact(q.Pow(cycle.Length) - cycle.Sign);
        return (rank - (witt == -1 ? 1 : 0) - cycles.Count(c => c.Sign == 1)) % 2 == 0 ? value : -value;
    }

    internal IEnumerable<SOEvenFourierTerm> TorusProjection(int limit)
    {
        if ((basis?.Cycles.Length ?? 1) > limit)
            throw new InvalidOperationException("The fixed torus projection exceeds maximumTerms.");
        return projection.Value.Terms;
    }

    private (Rational, SOEvenFourierTerm[]) Project()
    {
        if (basis == null)
            return (Rational.One, [new(Rational.One, [new(1, WittSign, -1, 1)])]);
        var norm = Rational.Zero;
        var terms = new List<SOEvenFourierTerm>();
        foreach (var c in basis.Cycles)
        {
            // The native A1 × A1 row axes place the positive two-cycle in
            // the second component. Transport that fork once, leaving the
            // vector-frame orientation of the torus itself unchanged.
            var cycle = Rank == 2 && c.Constituent != null ? c with { Constituent = 1 - c.Constituent } : c;
            var a = Rational.Zero;
            for (var i = 0; i < weights.Length; i++)
                if (!weights[i].IsZero) a += weights[i] * new Rational(weyl.RestrictedCharacter(basis.Characters[i], cycle));
            if (!a.IsInteger) throw new ArithmeticException("The fixed torus coefficient must be integral.");
            var z = c.Pair.Centralizer();
            if (c.Constituent == null) z /= 2;
            var weight = a / new Rational(z);
            norm += weight * a;
            if (!a.IsZero)
                terms.Add(new(weight, SOEvenExpansionCycle.From(c.Pair, -1), reverse: c.Constituent == 0));
        }
        if (norm < Rational.Zero || norm > Rational.One) throw new ArithmeticException("Invalid fixed torus norm.");
        return (norm, terms.ToArray());
    }

    internal static IEnumerable<SOEvenFixedCharacter> Canonical(int rank) =>
        ReciprocalSymbols.Orthogonal(rank).Select(s =>
            new SOEvenFixedCharacter(rank, (s.Upper.Count - s.Lower.Count) % 4 == 0 ? 1 : -1, s.Index));
}
