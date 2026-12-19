using System.Numerics;

namespace Chevie;

/// <summary>A fixed quadratic character on the named primary coordinate xᵢ, with exponent (q^d − ε)/2.</summary>
public readonly record struct SpQuadraticPower(string Orbit, LaurentPolynomial Exponent);

/// <summary>One coefficient times the free determinant characters and fixed quadratic powers.</summary>
/// <remarks>
/// The coefficient is A(q) + G B(q), where G is the positive real square root of q
/// for q ≡ 1 mod 4 and i times that square root for q ≡ 3 mod 4.
/// </remarks>
public sealed class SpInvolutionTerm
{
    /// <summary>The polynomial A in the branch coefficient.</summary>
    public LaurentPolynomial RationalPart { get; }

    /// <summary>The polynomial B multiplying the normalized Gauss root.</summary>
    public LaurentPolynomial GaussCoefficient { get; }

    /// <summary>One determinant product per named factor in supplied order.</summary>
    public IReadOnlyList<IReadOnlyList<SpDeterminantPower>> Arguments { get; }

    /// <summary>Fixed quadratic powers in canonical class orbit order, after cancelling pairs.</summary>
    public IReadOnlyList<SpQuadraticPower> QuadraticPowers { get; }

    internal SpInvolutionTerm(LaurentPolynomial rational, LaurentPolynomial gauss,
        SpDeterminantPower[][] arguments, SpQuadraticPower[] quadratic)
    {
        RationalPart = rational;
        GaussCoefficient = gauss;
        Arguments = Array.AsReadOnly(arguments.Select(Array.AsReadOnly).ToArray());
        QuadraticPowers = Array.AsReadOnly(quadratic);
    }
}

/// <summary>One residue branch of an odd-characteristic Sp character at dual −1.</summary>
public sealed class SpInvolutionBranch
{
    /// <summary>The residue of q modulo four, either 1 or 3.</summary>
    public int QMod4 { get; }

    /// <summary>Sign at −I before the factor (−1) raised to the multiplicity-weighted sum of free exponents.</summary>
    public int CoreCentralSign { get; }

    /// <summary>Nonzero terms in order of first occurrence of each argument tuple.</summary>
    public IReadOnlyList<SpInvolutionTerm> Terms { get; }

    internal SpInvolutionBranch(int residue, int sign, IEnumerable<SpInvolutionTerm> terms)
    {
        QMod4 = residue;
        CoreCentralSign = sign;
        Terms = Array.AsReadOnly(terms.ToArray());
    }
}

/// <summary>An individual ordinary Sp(2n, q) character with a uniform dual −1 factor for odd q.</summary>
/// <remarks>
/// Use ordered beta sets for the negative factor and an optional uniform row at dual +1.
/// The class eigenvalues ±1 carry independent rational labels. Their ranks may differ
/// from the ranks of the dual factors. The character is conditional on full, disjoint
/// reciprocal orbits for the free factors and on realization of the class profile.
/// </remarks>
public sealed class SpInvolutionSeriesExpression
{
    /// <summary>Supplied rational class, including both component labels when present.</summary>
    public SpJordanClass Class { get; }

    /// <summary>Ordered symbol of the positive-rank dual −1 space.</summary>
    public SpUniformOrthogonalSymbol Negative { get; }

    /// <summary>Uniform unipotent row at dual +1, or null for rank zero.</summary>
    public SpUniformResidual? Positive { get; }

    /// <summary>Free GL and GU orbits in determinant order.</summary>
    public IReadOnlyList<SpCharacterFactor> Factors { get; }

    /// <summary>Exact degree polynomial, common to both branches.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>Branches in order q ≡ 1, 3 modulo four.</summary>
    public IReadOnlyList<SpInvolutionBranch> Branches { get; }

    /// <summary>Expands the ordered character symbolically on the supplied class.</summary>
    /// <param name="label">The class in dimension 2n.</param>
    /// <param name="negative">Ordered uniform orthogonal symbol at dual −1.</param>
    /// <param name="factors">Named factors filling the remaining rank after the two fixed spaces.</param>
    /// <param name="positive">Optional uniform symplectic row at dual +1.</param>
    /// <param name="maximumTerms">Positive bound on Fourier and cycle expansions, matched points per choice and collected tuples.</param>
    /// <exception cref="ArgumentNullException">A required input or factor is null.</exception>
    /// <exception cref="ArgumentException">Ranks do not add to n or names repeat.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">A term limit is exceeded.</exception>
    public SpInvolutionSeriesExpression(SpJordanClass label, SpUniformOrthogonalSymbol negative,
        IReadOnlyList<SpCharacterFactor> factors, SpUniformResidual? positive = null, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(negative);
        ArgumentNullException.ThrowIfNull(factors);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        Negative = negative;
        Positive = positive;
        var available = label.Dimension / 2 - negative.Rank;
        if (available < (positive?.Rank ?? 0))
            throw new ArgumentException("The two dual spaces exceed the ambient rank.");
        (Factors, var sign) = SpCharacterDomain.LinearFactors(factors, available - (positive?.Rank ?? 0));
        (Degree, Branches) = SpInvolutionExpansion.Compute(label, negative, positive, Factors, sign, maximumTerms);
    }

    /// <summary>Checks the class and free dual orbits at an odd prime power without specializing the expression.</summary>
    /// <param name="fieldSize">Odd prime power q up to 2^53 − 1.</param>
    /// <param name="phases">Rational phases in <see cref="SpJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One exponent per named factor. Neither fixed dual space takes a mark.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents) =>
        SpCharacterDomain.Validate(Class, Factors.Select(f => (f.Degree, f.Sign)).ToArray(), fieldSize, phases, exponents);
}
