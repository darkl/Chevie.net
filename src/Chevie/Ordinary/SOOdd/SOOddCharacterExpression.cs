using System.Numerics;

namespace Chevie;

/// <summary>One polynomial coefficient times marked determinant characters and fixed quadratic phases.</summary>
public sealed class SOOddCharacterTerm
{
    /// <summary>Exact coefficient in q before the optional quadratic sign of −1.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>One product per character coordinate, in supplied order. GO/GSO selectors append the scalar character.</summary>
    public IReadOnlyList<IReadOnlyList<SpDeterminantPower>> Arguments { get; }
    /// <summary>Fixed quadratic powers on class primaries in input order.</summary>
    public IReadOnlyList<SpQuadraticPower> QuadraticPowers { get; }
    /// <summary>Whether the coefficient includes (−1)^((q − 1)/2).</summary>
    public bool QuadraticMinusOne { get; }

    internal SOOddCharacterTerm(LaurentPolynomial coefficient, SpDeterminantPower[][] arguments,
        SpQuadraticPower[] quadratic, bool minusOne) =>
        (Coefficient, Arguments, QuadraticPowers, QuadraticMinusOne) = (coefficient,
            Array.AsReadOnly(arguments.Select(Array.AsReadOnly).ToArray()), Array.AsReadOnly(quadratic), minusOne);

    internal LaurentPolynomial CoefficientAt(int residue) =>
        residue == 3 && QuadraticMinusOne ? -Coefficient : Coefficient;

    internal SOOddCharacterTerm AtResidue(int residue) => new(CoefficientAt(residue),
        Arguments.Select(a => a.ToArray()).ToArray(), QuadraticPowers.ToArray(), false);
}

/// <summary>A residue case after evaluating all quadratic signs of −1.</summary>
public sealed class SOOddCharacterBranch
{
    /// <summary>Residue 1 or 3 of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Nonzero terms in encounter order.</summary>
    public IReadOnlyList<SOOddCharacterTerm> Terms { get; }
    internal SOOddCharacterBranch(int residue, IEnumerable<SOOddCharacterTerm> terms) =>
        (QMod4, Terms) = (residue, Array.AsReadOnly(terms.Select(t => t.AtResidue(residue)).ToArray()));
}

/// <summary>Exact ordinary irreducible values on supplied odd-dimensional SO Jordan classes.</summary>
/// <remarks>The two fixed dual factors use symplectic unipotent rows. All localized Fourier
/// terms are retained, including nonuniform contributions. Field and orbit conditions remain symbolic.</remarks>
public sealed class SOOddCharacterExpression
{
    /// <summary>Supplied class, retaining its rational fixed labels and Witt form.</summary>
    public SOOddJordanClass Class { get; }
    /// <summary>Free signed GL/U dual factors in determinant input order.</summary>
    public IReadOnlyList<SpCharacterFactor> Factors { get; }
    /// <summary>Symplectic unipotent row at dual +1, when present.</summary>
    public SpResidualCharacter? Positive { get; }
    /// <summary>Symplectic unipotent row at dual −1, when present.</summary>
    public SpResidualCharacter? Negative { get; }
    /// <summary>Whether an additional spinor-norm twist was requested.</summary>
    public bool SpinorTwist { get; }
    /// <summary>Positive ordinary degree as an exact polynomial in q.</summary>
    public LaurentPolynomial Degree { get; }
    /// <summary>Collected terms before selecting the residue of q modulo four.</summary>
    public IReadOnlyList<SOOddCharacterTerm> Terms { get; }
    /// <summary>Both residue cases when a quadratic sign of −1 occurs, otherwise an empty list.</summary>
    public IReadOnlyList<SOOddCharacterBranch> Branches { get; }

    /// <summary>Constructs a symbolic value without choosing a field or marked eigenvalues.</summary>
    /// <param name="label">An arbitrary complete odd SO Jordan profile.</param>
    /// <param name="factors">Distinct named reciprocal dual orbits filling the remaining rank.</param>
    /// <param name="positive">Unipotent row on the positive dual factor.</param>
    /// <param name="negative">Unipotent row on the negative dual factor.</param>
    /// <param name="spinorTwist">Apply an additional spinor-norm character.</param>
    /// <param name="maximumTerms">Positive bound on Fourier expansions, matched points and collected tuples.</param>
    /// <exception cref="ArgumentException">The ranks or factor names are incompatible.</exception>
    /// <exception cref="InvalidOperationException">The expansion exceeds the term budget.</exception>
    public SOOddCharacterExpression(SOOddJordanClass label, IReadOnlyList<SpCharacterFactor> factors,
        SpResidualCharacter? positive = null, SpResidualCharacter? negative = null,
        bool spinorTwist = false, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(factors);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        Positive = positive;
        Negative = negative;
        SpinorTwist = spinorTwist;
        var remaining = label.Dimension / 2 - (positive?.Rank ?? 0) - (negative?.Rank ?? 0);
        if (remaining < 0) throw new ArgumentException("The fixed dual ranks exceed the ambient rank.");
        (Factors, var sign) = SpCharacterDomain.LinearFactors(factors, remaining);
        if (positive == null && negative != null)
        {
            (positive, negative) = (negative, null);
            spinorTwist = !spinorTwist;
        }
        (Degree, Terms) = SOOddExpansion.Compute(label, Factors, positive, negative, spinorTwist, sign, maximumTerms);
        Branches = Terms.Any(t => t.QuadraticMinusOne) ? Array.AsReadOnly(new[] {
            new SOOddCharacterBranch(1, Terms), new SOOddCharacterBranch(3, Terms) }) : [];
    }

    /// <summary>Checks both marked domains, including for an empty symbolic value.</summary>
    /// <param name="fieldSize">Odd prime power of arbitrary-precision size, with characteristic at most 2^53 − 1.</param>
    /// <param name="phases">One rational turn per class primary in canonical order.</param>
    /// <param name="exponents">One integer per free dual factor in supplied order.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents) =>
        SpCharacterDomain.ValidateOrbits(Class.Primary, Factors.Select(f => (f.Degree, f.Sign)).ToArray(),
            fieldSize, phases, exponents);

    /// <summary>Evaluates exact cyclotomic phases and the appropriate residue case at a validated point.</summary>
    /// <param name="fieldSize">Odd prime power of arbitrary-precision size, with characteristic at most 2^53 − 1.</param>
    /// <param name="phases">Rational turns in canonical class-primary order.</param>
    /// <param name="exponents">Integer exponents in free dual-factor order.</param>
    /// <returns>The ordinary degree, exact value and contributions in symbolic order.</returns>
    /// <exception cref="ArgumentException">The marks have an incorrect count, period or signed return, or intersect.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
    {
        ValidateParameters(fieldSize, phases, exponents);
        return SpecializeValidated(fieldSize, phases, exponents);
    }

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
    {
        var residue = (int)(fieldSize % 4);
        var pairing = new SpSpecialization(Class.Primary.Select(p => p.Orbit), fieldSize, phases, exponents);
        return pairing.Sum(Degree, Terms.Select(t => (
            t.CoefficientAt(residue),
            pairing.DeterminantPhase(t.Arguments) + pairing.QuadraticPhase(t.QuadraticPowers))));
    }
}
