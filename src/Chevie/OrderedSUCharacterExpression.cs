using System.Numerics;

namespace Chevie;

// Adapted from OrderedUnitaryCharacter.ts in TsChevie (MIT, see PROVENANCE.md).
/// <summary>An individual SU constituent with fixed Whittaker ordering and class origin.</summary>
/// <remarks>
/// Construct with <see cref="SUCharacterExpression.OrderedConstituent"/>. The row index uses the
/// unitary regular Whittaker datum. The supplied class origin is marked by a Hermitian isometry.
/// Both <see cref="Specialize"/> and <see cref="SpecializePSU"/> check the full self-twist order
/// and translation on signed dual slots. The latter also checks the SU center.
/// </remarks>
public sealed class OrderedSUCharacterExpression
{
    private readonly TypeATraceDomain domain;
    private readonly int maximumTerms;

    /// <summary>The original SU class label and GU restriction.</summary>
    public SUCharacterExpression Source { get; }

    /// <summary>Declared order h of the full rational determinant self-twist group.</summary>
    public int Order { get; }

    /// <summary>Zero-based constituent index in the Whittaker normalization.</summary>
    public int Index { get; }

    /// <summary>Translation by 1/h in factor order, then signed Frobenius order.</summary>
    public IReadOnlyList<int> DeterminantPermutation { get; }

    /// <summary>Hermitian cut determinant exponent of the chosen class origin, reduced modulo <see cref="Order"/>.</summary>
    /// <remarks>The Fourier weight uses the relative class label plus this exponent minus <see cref="Index"/>.
    /// Retain the original exponent if you plan to change origins. The class splitting index can differ
    /// from the self-twist order.</remarks>
    public int OriginPower { get; }

    /// <summary>Square class of the scale of the absolute-trace additive character.</summary>
    public int AdditiveCharacterSquareClass { get; }

    /// <summary>Ordinary GU degree divided by h.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>Divisor components in increasing order, beginning with the ambient GU term.</summary>
    public IReadOnlyList<SUTraceComponent> Components { get; }

    /// <summary>Symbolic terms in divisor order and then GU term order, including zero weights.
    /// Each specialization returns one <see cref="SUTraceContribution"/> per term in the same order.</summary>
    public IReadOnlyList<SUTraceTerm> Terms { get; }

    internal OrderedSUCharacterExpression(SUCharacterExpression source, int order, int index,
        IReadOnlyList<int> determinantPermutation, int originPower, int additiveCharacterSquareClass, int maximumTerms)
    {
        domain = new TypeATraceDomain(source.Lift.Expansion, order, index, determinantPermutation,
            originPower, additiveCharacterSquareClass, maximumTerms);
        Source = source;
        Order = order;
        Index = index;
        OriginPower = domain.OriginPower;
        AdditiveCharacterSquareClass = additiveCharacterSquareClass;
        this.maximumTerms = maximumTerms;
        DeterminantPermutation = domain.DeterminantPermutation;
        Degree = source.Lift.Degree * new Rational(1, order);

        var components = new List<SUTraceComponent>();
        var terms = new List<SUTraceTerm>();
        foreach (var c in SUTraceComponent.Build(this, domain, maximumTerms))
        {
            if (c.Source.Terms.Count > maximumTerms - terms.Count)
                throw new InvalidOperationException("The ordered SU expression exceeds maximumTerms.");
            components.Add(c);
            foreach (var t in c.Source.Terms)
                terms.Add(new(c.Order, c.Coefficient * t.Coefficient, c.RegularScalar, t.Arguments));
        }
        Components = components.AsReadOnly();
        Terms = terms.AsReadOnly();
    }

    /// <summary>Validates the marked class and full self-twist and evaluates the ordered Fourier sum exactly.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">Rational phases modulo one in the original primary order.</param>
    /// <param name="exponents">Dual exponents in the original GU factor order.</param>
    /// <returns>Specialized degree, cyclotomic value and term contributions in symbolic order.</returns>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size or relative class label is invalid.</exception>
    /// <exception cref="ArgumentException">The class, dual orbits, self-twist or additive scale fails validation.</exception>
    /// <exception cref="InvalidOperationException">A remaining prime-field Gauss sum exceeds the term limit.</exception>
    /// <exception cref="OverflowException">A required cyclotomic conductor exceeds the supported integer range.</exception>
    public (Rational Degree, Cyclotomic Value, IReadOnlyList<SUTraceContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        SpecializeCore(fieldSize, phases, exponents, descendToPSU: false);

    /// <summary>Evaluates this ordered constituent on a PSU(n, q) class using a marked SU lift.</summary>
    /// <param name="fieldSize">A prime power q in the range 2 through 2^53 − 1.</param>
    /// <param name="phases">Rational phases modulo one in the primary order of the supplied SU lift.</param>
    /// <param name="exponents">Dual exponents in the original GU factor order.</param>
    /// <returns>The degree, exact value and ordered contributions on the lift, with no scalar multiplicity.</returns>
    /// <remarks>
    /// The original dual exponents weighted by partition size must sum to zero modulo gcd(n, q + 1).
    /// Central multiplication preserves the unipotent part. Keep the Whittaker index and Hermitian
    /// cut mark fixed across lifts. When changing the column origin, adjust
    /// <see cref="SUCharacterExpression.LabelPower"/> to preserve its sum with the supplied origin
    /// exponent modulo the class splitting index. Use the exponent before reduction modulo <see cref="Order"/>.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size or relative class label is invalid.</exception>
    /// <exception cref="ArgumentException">The SU center acts nontrivially or an SU specialization check fails.</exception>
    /// <exception cref="InvalidOperationException">A remaining prime-field Gauss sum exceeds the term limit.</exception>
    /// <exception cref="OverflowException">A required cyclotomic conductor exceeds the supported integer range.</exception>
    public (Rational Degree, Cyclotomic Value, IReadOnlyList<SUTraceContribution> Terms) SpecializePSU(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        SpecializeCore(fieldSize, phases, exponents, descendToPSU: true);

    private (Rational Degree, Cyclotomic Value, IReadOnlyList<SUTraceContribution> Terms) SpecializeCore(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents, bool descendToPSU)
    {
        var field = Source.ValidateMarkedClass(fieldSize, phases);
        if (field.Prime == 2 && AdditiveCharacterSquareClass < 0)
            throw new ArgumentException("All additive scales are squares in characteristic two.", nameof(AdditiveCharacterSquareClass));
        var spectrum = Source.CheckedSpectrum(fieldSize, exponents, descendToPSU);
        var dual = domain.ValidateTwist(spectrum);
        var byName = Source.Lift.Class.Primary.Select((p, i) => (p.Orbit, Phase: phases[i]))
            .ToDictionary(x => x.Orbit, x => x.Phase);
        var result = new List<SUTraceContribution>(Terms.Count);
        var value = Cyclotomic.Zero;
        foreach (var c in Components)
        {
            var residues = c.Coordinates.Select((a, i) =>
                a.Exponent(fieldSize, dual, c.Source.Factors[i].Degree)).ToArray();
            var scalar = c.RegularScalar?.Evaluate(fieldSize, field, AdditiveCharacterSquareClass, maximumTerms) ?? Cyclotomic.One;
            foreach (var term in c.Source.Terms)
            {
                var coefficient = Terms[result.Count].Coefficient.Evaluate(fieldSize);
                var theta = CharacterFactor(term, fieldSize, byName, residues);
                var contribution = new SUTraceContribution(c.Order, coefficient, theta, scalar);
                result.Add(contribution);
                value += contribution.Contribution;
            }
        }
        return (Degree.Evaluate(fieldSize), value, result.AsReadOnly());
    }

    // Apply each compressed exponent to its product of norm powers in Q/Z.
    private static Cyclotomic CharacterFactor(GUCharacterTerm term, BigInteger q,
        IReadOnlyDictionary<string, Rational> phases, BigInteger[] residues)
    {
        BigInteger Power(long degree) => BigInteger.Pow(q, checked((int)degree));
        var phase = Rational.Zero;
        for (var j = 0; j < term.Arguments.Count; j++)
            foreach (var p in term.Arguments[j])
            {
                var x = phases[p.Orbit];
                if (p.InverseConjugatePower != 0) x *= -BigInteger.Pow(q, p.InverseConjugatePower);
                var norm = (Power(p.FieldDegree) - 1) / (Power(p.NormDegree) - 1);
                phase += x * norm * Power(p.FrobeniusPower) * p.Exponent * residues[j];
            }
        var order = (int)phase.Denominator;
        var power = (int)(phase.Numerator % phase.Denominator);
        return Cyclotomic.RootOfUnity(order).Pow(power < 0 ? power + order : power);
    }
}
