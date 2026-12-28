using System.Numerics;

namespace Chevie;

/// <summary>One selected Sp character value, retaining the exact native expansion for the dual series.</summary>
public sealed class SpSelectedExpression
{
    /// <summary>Expansion when the dual −1 space is absent, otherwise null.</summary>
    public SpLeviCharacterExpression? Levi { get; }
    /// <summary>Ordered field branches for a positive-rank dual −1 space, otherwise null.</summary>
    public SpOrthogonalCharacterExpression? Orthogonal { get; }
    /// <summary>Ordinary degree as a polynomial in q.</summary>
    public LaurentPolynomial Degree => Levi?.Degree ?? Orthogonal!.Degree;

    internal SpSelectedExpression(ReciprocalCharacterFamily row, SpJordanClass label, int maximumTerms)
        : this(row.Positive, row.Negative, row.Orbits, label, maximumTerms) { }

    internal SpSelectedExpression(ReciprocalRow row, SpJordanClass label, int maximumTerms)
        : this(row.Positive, row.Negative, row.Profile.Orbits, label, maximumTerms) { }

    private SpSelectedExpression(ReciprocalSymbol first, ReciprocalSymbol? second,
        IReadOnlyList<ReciprocalOrbit> orbits, SpJordanClass label, int maximumTerms)
    {
        var positive = first.Rank == 0 ? null : new SpResidualCharacter(first.Rank, first.Index);
        var factors = orbits.Select(p =>
            new SpCharacterFactor(p.Name, p.Degree, p.Sign, p.Partition.ToArray())).ToArray();
        if (second is { } negative)
            Orthogonal = new(label, new SpOrthogonalSymbol(negative.Upper, negative.Lower), factors, positive, maximumTerms);
        else
            Levi = new(label, positive, factors, maximumTerms);
    }
}

/// <summary>Symbolic and exact ordinary values for selected pairs in Sp(2n, q) at odd q.</summary>
public sealed class SpCharacterSelector : ReciprocalFamilySelector
{
    private readonly LastExpression<(string, string), SpSelectedExpression> previous = new();
    private readonly int maximumTerms;

    internal SpCharacterSelector(int rank, int maximumTerms) : base(rank, symplectic: true)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        this.maximumTerms = maximumTerms;
    }

    /// <summary>Expands one row and class from this catalog, preserving ordered symbols and Gauss terms.</summary>
    /// <exception cref="ArgumentException">An identifier does not belong to this group, rank and side.</exception>
    /// <exception cref="InvalidOperationException">The expansion exceeds the term budget.</exception>
    public SpSelectedExpression Expression(string characterId, string classId)
    {
        var row = Row(characterId);
        var column = Column(classId);
        return previous.Get((row.Id, column.Id), () => new(row, column.SymplecticClass, maximumTerms));
    }

    /// <summary>Evaluates an ordinary value at a marked point, checking full and disjoint reciprocal orbits.</summary>
    /// <param name="characterId">Selected character identifier.</param>
    /// <param name="classId">Selected class identifier.</param>
    /// <param name="fieldSize">Odd prime power q at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Rational turns modulo one for exactly the class names x1, x2, …</param>
    /// <param name="exponents">Dual exponents in k1, k2, … order, one per free orbit.</param>
    /// <returns>The ordinary degree and exact cyclotomic value with its possible square root.</returns>
    public (BigInteger Degree, CyclotomicRadicalValue Value) Specialize(string characterId, string classId,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        var orbits = Column(classId).Orbits;
        var phases = SelectorPhases.Named(eigenvalues, orbits.Count, i => orbits[i].Name);
        var expression = Expression(characterId, classId);
        if (expression.Orthogonal is { } orthogonal) return orthogonal.Specialize(fieldSize, phases, exponents);
        var result = expression.Levi!.Specialize(fieldSize, phases, exponents);
        return (result.Degree, new(result.Value));
    }
}
