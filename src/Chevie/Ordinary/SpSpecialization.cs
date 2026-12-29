using System.Numerics;

namespace Chevie;

/// <summary>One specialized signed character term in symbolic expression order.</summary>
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

    internal CyclotomicRadicalValue(Cyclotomic constant) =>
        (Constant, RadicalCoefficient, Radicand) = (constant, Cyclotomic.Zero, 1);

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
    private readonly IReadOnlyList<BigInteger> exponents;
    private readonly CharacterPhases pairing;

    internal SpSpecialization(SpJordanClass label, BigInteger q, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents)
        : this(label.Primary.Select(p => p.Orbit), q, phases, exponents) { }

    internal SpSpecialization(IEnumerable<string> names, BigInteger q, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents)
    {
        this.q = q;
        pairing = new(q, names, phases, exponents);
        this.exponents = exponents;
    }

    private Rational Phase(SpDeterminantPower power)
    {
        var phase = power.Root switch
        {
            1 => Rational.Zero,
            -1 => new Rational(1, 2),
            _ => pairing[power.Orbit!]
        };
        return pairing.Power(phase, power.FrobeniusPower, power.Exponent,
            power.NormFromDegree ?? 1, power.NormToDegree ?? 1, power.InvertedInNorm);
    }

    internal Rational QuadraticPhase(IEnumerable<SpQuadraticPower> powers) =>
        powers.Aggregate(Rational.Zero, (sum, p) => sum + pairing[p.Orbit] * p.Exponent.Evaluate(q));

    internal Rational TorusPhase(SpDeligneLusztigTerm term)
    {
        var phase = Rational.Zero;
        for (var i = 0; i < term.Atoms.Count; i++)
            phase += Phase(SpDeterminantPower.FromAtom(term.Atoms[i])) * exponents[i];
        return phase;
    }

    internal Rational DeterminantPhase(IReadOnlyList<IReadOnlyList<SpDeterminantPower>> arguments) =>
        pairing.Pair(arguments, Phase);

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SumEvenOrthogonal(
        LaurentPolynomial degree, IReadOnlyList<SOEvenCharacterTerm> terms) => Sum(degree, terms.Select(t => (
            t.QuadraticMinusOne && q % 4 == 3 ? -t.Coefficient : t.Coefficient,
            DeterminantPhase(t.Arguments) + QuadraticPhase(t.QuadraticPowers))));

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Sum(
        LaurentPolynomial degree, IEnumerable<(LaurentPolynomial Coefficient, Rational Phase)> terms) =>
        pairing.Sum(degree, terms, static (coefficient, theta) => new SpCharacterContribution(coefficient, theta));

    internal (Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SumTerms(
        IEnumerable<(LaurentPolynomial Coefficient, Rational Phase)> terms) =>
        pairing.SumTerms(terms, static (coefficient, theta) => new SpCharacterContribution(coefficient, theta));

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
                phase += pairing[power.Orbit] * power.Exponent.Evaluate(q);
            var theta = pairing.Theta(phase);
            constant += theta * term.RationalPart.Evaluate(q);
            gauss += theta * term.GaussCoefficient.Evaluate(q);
        }
        return (pairing.Degree(row.Degree), new(constant, gauss, field.Prime, field.Exponent, imaginary));
    }
}
