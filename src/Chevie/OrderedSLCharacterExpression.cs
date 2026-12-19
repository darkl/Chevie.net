using System.Numerics;

namespace Chevie;

// Adapted from OrderedLinearCharacter.ts in TsChevie (MIT, see PROVENANCE.md).
/// <summary>An individual SL constituent with fixed Whittaker ordering and class origin.</summary>
/// <remarks>
/// Construct with <see cref="SLCharacterExpression.OrderedConstituent"/>. Both <see cref="Specialize"/>
/// and <see cref="SpecializePSL"/> check the full self-twist order and the supplied permutation
/// against the dual exponents. The relative label and its Jordan basis origin are caller supplied.
/// <see cref="SpecializePSL"/> also checks the action of the SL center on the original GL row.
/// </remarks>
public sealed class OrderedSLCharacterExpression
{
    private readonly SLTraceDomain domain;
    private readonly int maximumTerms;

    /// <summary>The original SL class label and GL restriction.</summary>
    public SLCharacterExpression Source { get; }

    /// <summary>Declared order h of the full rational determinant self-twist group.</summary>
    public int Order { get; }

    /// <summary>Zero-based constituent index in the Whittaker normalization.</summary>
    public int Index { get; }

    /// <summary>Translation by 1/h in factor order, then Frobenius order.</summary>
    public IReadOnlyList<int> DeterminantPermutation { get; }

    /// <summary>Jordan-basis determinant exponent of the chosen class origin, reduced modulo <see cref="Order"/>.</summary>
    /// <remarks>The Fourier weight uses the relative class label plus this exponent minus <see cref="Index"/>.
    /// Retain the original exponent if you plan to change origins. The class splitting index can differ
    /// from the self-twist order.</remarks>
    public int OriginPower { get; }

    /// <summary>Square class of the scale of the absolute-trace additive character.</summary>
    public int AdditiveCharacterSquareClass { get; }

    /// <summary>Whittaker interval lengths given by the degree-weighted column lengths of the dual partitions.</summary>
    public IReadOnlyList<int> WhittakerIntervals { get; }

    /// <summary>Ordinary GL degree divided by h.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>Divisor components in increasing order, beginning with the ambient GL term.</summary>
    public IReadOnlyList<SLTraceComponent> Components { get; }

    /// <summary>Symbolic terms in divisor order and then GL term order, including zero weights.
    /// Each specialization returns one <see cref="SLTraceContribution"/> per term in the same order.</summary>
    public IReadOnlyList<SLTraceTerm> Terms { get; }

    internal OrderedSLCharacterExpression(SLCharacterExpression source, int order, int index,
        IReadOnlyList<int> determinantPermutation, int originPower, int additiveCharacterSquareClass, int maximumTerms)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(index);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(index, order);
        ArgumentNullException.ThrowIfNull(determinantPermutation);
        if (additiveCharacterSquareClass is not (1 or -1))
            throw new ArgumentOutOfRangeException(nameof(additiveCharacterSquareClass));
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);

        Source = source;
        Order = order;
        Index = index;
        OriginPower = (int)(((long)originPower % order + order) % order);
        AdditiveCharacterSquareClass = additiveCharacterSquareClass;
        this.maximumTerms = maximumTerms;
        var factors = source.Lift.Factors;
        var permutation = determinantPermutation.ToArray();
        domain = new SLTraceDomain(factors, order, permutation);
        DeterminantPermutation = Array.AsReadOnly(permutation);
        Degree = source.Lift.Degree * new Rational(1, order);
        WhittakerIntervals = Array.AsReadOnly(Enumerable.Range(0, factors.Max(f => f.Partition[0]))
            .Select(j => factors.Sum(f => f.Degree * f.Partition.Count(k => k > j))).ToArray());

        var components = new List<SLTraceComponent>();
        var terms = new List<SLTraceTerm>();
        foreach (var c in SLTraceComponent.Build(this, domain, maximumTerms))
        {
            if (c.Source.Terms.Count > maximumTerms - terms.Count)
                throw new InvalidOperationException("The ordered SL expression exceeds maximumTerms.");
            components.Add(c);
            foreach (var t in c.Source.Terms)
                terms.Add(new(c.Order, c.Coefficient * t.Coefficient, c.Gauss, t.Arguments));
        }
        Components = components.AsReadOnly();
        Terms = terms.AsReadOnly();
    }

    /// <summary>Validates the marked class and full self-twist and evaluates the ordered Fourier sum exactly.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">Rational phases modulo one in the original primary order.</param>
    /// <param name="exponents">Dual exponents in the original GL factor order.</param>
    /// <returns>Specialized degree, cyclotomic value and term contributions in symbolic order.</returns>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size or relative class label is invalid.</exception>
    /// <exception cref="ArgumentException">The class, dual orbits, self-twist or additive scale fails validation.</exception>
    /// <exception cref="InvalidOperationException">A remaining prime-field Gauss sum exceeds the term limit.</exception>
    /// <exception cref="OverflowException">A required cyclotomic conductor exceeds the supported integer range.</exception>
    public (Rational Degree, Cyclotomic Value, IReadOnlyList<SLTraceContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        SpecializeCore(fieldSize, phases, exponents, descendToPSL: false);

    /// <summary>Evaluates this ordered constituent on PSL(n, q) using a marked determinant-one lift.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">Rational phases modulo one in the primary order of the supplied SL lift.</param>
    /// <param name="exponents">Dual exponents in the original GL factor order.</param>
    /// <returns>The same degree, value and ordered contributions as on the lift, with no scalar multiplicity.</returns>
    /// <remarks>
    /// The dual exponents weighted by partition size must sum to zero modulo gcd(n, q − 1).
    /// A central scalar preserves the unipotent part. Keep the same determinant mark and Whittaker
    /// index across lifts. If the origin changes, adjust <see cref="SLCharacterExpression.LabelPower"/>
    /// to preserve its sum with the supplied origin exponent modulo the class splitting index.
    /// Use the exponent before reduction modulo <see cref="Order"/> for this adjustment.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size or relative class label is invalid.</exception>
    /// <exception cref="ArgumentException">The SL center acts nontrivially or an SL specialization check fails.</exception>
    /// <exception cref="InvalidOperationException">A remaining prime-field Gauss sum exceeds the term limit.</exception>
    /// <exception cref="OverflowException">A required cyclotomic conductor exceeds the supported integer range.</exception>
    public (Rational Degree, Cyclotomic Value, IReadOnlyList<SLTraceContribution> Terms) SpecializePSL(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        SpecializeCore(fieldSize, phases, exponents, descendToPSL: true);

    private (Rational Degree, Cyclotomic Value, IReadOnlyList<SLTraceContribution> Terms) SpecializeCore(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents, bool descendToPSL)
    {
        var field = Source.ValidateMarkedClass(fieldSize, phases);
        if (field.Prime == 2 && AdditiveCharacterSquareClass < 0)
            throw new ArgumentException("All additive scales are squares in characteristic two.", nameof(AdditiveCharacterSquareClass));
        var spectrum = Source.CheckedSpectrum(fieldSize, exponents, descendToPSL);
        var dual = domain.ValidateTwist(fieldSize, spectrum);
        var byName = Source.Lift.Class.Primary.Select((p, i) => (p.Orbit, Phase: phases[i]))
            .ToDictionary(x => x.Orbit, x => x.Phase);
        var result = new List<SLTraceContribution>(Terms.Count);
        var value = Cyclotomic.Zero;
        foreach (var c in Components)
        {
            var residues = c.Coordinates.Select((a, i) =>
                a.Exponent(fieldSize, dual, c.Source.Factors[i].Degree)).ToArray();
            var gauss = c.Gauss?.Evaluate(fieldSize, field, AdditiveCharacterSquareClass, maximumTerms) ?? Cyclotomic.One;
            foreach (var term in c.Source.Terms)
            {
                var coefficient = Terms[result.Count].Coefficient.Evaluate(fieldSize);
                var theta = CharacterFactor(term, fieldSize, byName, residues);
                var contribution = new SLTraceContribution(c.Order, coefficient, theta, gauss);
                result.Add(contribution);
                value += contribution.Contribution;
            }
        }
        return (Degree.Evaluate(fieldSize), value, result.AsReadOnly());
    }

    // Apply each compressed exponent to its product of norm powers in Q/Z.
    private static Cyclotomic CharacterFactor(GLCharacterTerm term, BigInteger q,
        IReadOnlyDictionary<string, Rational> phases, BigInteger[] residues)
    {
        var phase = Rational.Zero;
        for (var j = 0; j < term.Arguments.Count; j++)
            foreach (var p in term.Arguments[j])
            {
                var norm = (BigInteger.Pow(q, p.OrbitDegree) - 1) / (BigInteger.Pow(q, p.NormDegree) - 1);
                phase += phases[p.Orbit] * norm * BigInteger.Pow(q, p.FrobeniusPower) * p.Exponent * residues[j];
            }
        var order = (int)phase.Denominator;
        var power = (int)(phase.Numerator % phase.Denominator);
        return Cyclotomic.RootOfUnity(order).Pow(power < 0 ? power + order : power);
    }
}
