using System.Numerics;

namespace Chevie;

/// <summary>One specialized regular or Levi term in the order of the symbolic expression.</summary>
/// <param name="Coefficient">The signed polynomial coefficient evaluated at the field size.</param>
/// <param name="Theta">The exact product of the marked determinant character values.</param>
public sealed record SpCharacterContribution(Rational Coefficient, Cyclotomic Theta)
{
    /// <summary>The summand contributed to the ordinary character value.</summary>
    public Cyclotomic Contribution => Theta * Coefficient;
}

/// <summary>An exact value A + B√d with cyclotomic coordinates and a positive square root.</summary>
/// <remarks>Square factors are extracted from the field size. The imaginary unit, when needed, belongs to B.</remarks>
public sealed record CyclotomicRadicalValue
{
    /// <summary>Constant coordinate A, including the entire value when d = 1.</summary>
    public Cyclotomic Constant { get; }

    /// <summary>Coefficient B of the positive real root √d.</summary>
    public Cyclotomic RadicalCoefficient { get; }

    /// <summary>Squarefree radicand d, equal to one when B vanishes.</summary>
    public long Radicand { get; }

    // InvolutionSeries.ts and CyclotomicHalfPolynomial.ts (MIT, see PROVENANCE.md).
    // The preferred Gauss root is positive real or positive imaginary according
    // to q mod 4, independently of the trace additive character of an extension.
    internal CyclotomicRadicalValue(Cyclotomic constant, Cyclotomic gauss, long prime, int extension, bool imaginary)
    {
        var coefficient = gauss * new Rational(BigInteger.Pow(prime, extension / 2));
        if (imaginary && !coefficient.IsZero) coefficient *= Cyclotomic.RootOfUnity(4);
        if (extension % 2 == 0)
        {
            constant += coefficient;
            coefficient = Cyclotomic.Zero;
        }
        Constant = constant;
        RadicalCoefficient = coefficient;
        Radicand = coefficient.IsZero ? 1 : prime;
    }

    /// <summary>Formats both coordinates exactly.</summary>
    public override string ToString() => RadicalCoefficient.IsZero ? Constant.ToString()
        : $"({Constant}) + ({RadicalCoefficient})*sqrt({Radicand})";
}

// TsChevie EvenCharacterSpecialization.ts and EigenvalueSpecialization.ts
// (MIT, see PROVENANCE.md). Work in Q/Z until all factors of one term have
// been combined, so only the reduced phase needs a cyclotomic field.
internal sealed class SpSpecialization
{
    private readonly BigInteger q;
    private readonly Dictionary<string, Rational> byOrbit;
    private readonly IReadOnlyList<BigInteger> exponents;
    private readonly Dictionary<Rational, Cyclotomic> roots = [];

    internal SpSpecialization(SpJordanClass label, BigInteger q, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents)
    {
        this.q = q;
        this.exponents = exponents;
        byOrbit = label.Primary.Select((p, i) => (p.Orbit, Phase: TypeAClassPhases.ModuloOne(phases[i])))
            .ToDictionary(p => p.Orbit, p => p.Phase);
    }

    private Rational Phase(SpDeterminantPower power)
    {
        var phase = power.Root switch
        {
            1 => Rational.Zero,
            -1 => new Rational(1, 2),
            _ => byOrbit[power.Orbit!]
        };
        var multiplier = BigInteger.Pow(q, power.FrobeniusPower) * power.Exponent;
        if (power.InvertedInNorm) multiplier = -multiplier;
        if (power.NormFromDegree is int from && power.NormToDegree is int to)
            multiplier *= (BigInteger.Pow(q, from) - 1) / (BigInteger.Pow(q, to) - 1);
        return phase * multiplier;
    }

    internal Rational TorusPhase(SpDeligneLusztigTerm term)
    {
        var phase = Rational.Zero;
        for (var i = 0; i < term.Atoms.Count; i++)
            phase += Phase(SpDeterminantPower.FromAtom(term.Atoms[i])) * exponents[i];
        return phase;
    }

    internal Rational DeterminantPhase(IReadOnlyList<IReadOnlyList<SpDeterminantPower>> arguments)
    {
        var phase = Rational.Zero;
        for (var i = 0; i < arguments.Count; i++)
            foreach (var power in arguments[i]) phase += Phase(power) * exponents[i];
        return phase;
    }

    private Cyclotomic Theta(Rational phase)
    {
        phase = TypeAClassPhases.ModuloOne(phase);
        if (phase.IsZero) return Cyclotomic.One;
        if (roots.TryGetValue(phase, out var value)) return value;
        return roots[phase] = Cyclotomic.RootOfUnity((int)phase.Denominator).Pow((int)phase.Numerator);
    }

    private BigInteger Degree(LaurentPolynomial polynomial)
    {
        var degree = polynomial.Evaluate(q);
        if (!degree.IsInteger) throw new ArithmeticException("The specialized character degree must be integral.");
        return degree.Numerator;
    }

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Sum(
        LaurentPolynomial degree, IEnumerable<(LaurentPolynomial Coefficient, Rational Phase)> terms)
    {
        var result = new List<SpCharacterContribution>();
        var value = Cyclotomic.Zero;
        foreach (var (coefficient, phase) in terms)
        {
            var term = new SpCharacterContribution(coefficient.Evaluate(q), Theta(phase));
            result.Add(term);
            value += term.Contribution;
        }
        return (Degree(degree), value, result.AsReadOnly());
    }

    internal (BigInteger Degree, CyclotomicRadicalValue Value) OrderedSum(
        SpOrthogonalCharacterExpression row, (long Prime, int Exponent) field)
    {
        var imaginary = q % 4 == 3;
        var constant = Cyclotomic.Zero;
        var gauss = Cyclotomic.Zero;
        foreach (var term in row.Branches[imaginary ? 1 : 0].Terms)
        {
            var phase = DeterminantPhase(term.Arguments);
            foreach (var power in term.QuadraticPowers)
                phase += byOrbit[power.Orbit] * power.Exponent.Evaluate(q);
            var theta = Theta(phase);
            constant += theta * term.RationalPart.Evaluate(q);
            gauss += theta * term.GaussCoefficient.Evaluate(q);
        }
        return (Degree(row.Degree), new(constant, gauss, field.Prime, field.Exponent, imaginary));
    }
}
