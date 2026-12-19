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

/// <summary>An ordered Sp character with a uniform dual −1 factor and optional uniform dual +1 row.</summary>
/// <remarks>Use <see cref="SpOrthogonalCharacterExpression"/> for all orthogonal symbols.</remarks>
public sealed class SpInvolutionSeriesExpression : SpOrthogonalCharacterExpression
{
    /// <summary>Uniform orthogonal symbol supplied to this expression.</summary>
    public SpUniformOrthogonalSymbol Negative => (SpUniformOrthogonalSymbol)NegativeSymbol;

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
        : base(label, negative, factors, positive, maximumTerms) { }
}
