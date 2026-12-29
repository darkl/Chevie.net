namespace Chevie;

/// <summary>An even-dimensional SO or O coefficient with marked determinant and quadratic arguments.</summary>
public sealed class SOEvenCharacterTerm
{
    /// <summary>Exact polynomial in q before the optional quadratic sign of −1.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>One determinant product per free dual factor in the character's supplied order.</summary>
    public IReadOnlyList<IReadOnlyList<SpDeterminantPower>> Arguments { get; }
    /// <summary>Prescribed quadratic characters on the marked class primaries.</summary>
    public IReadOnlyList<SpQuadraticPower> QuadraticPowers { get; }
    /// <summary>Whether to multiply by (−1)^((q − 1)/2).</summary>
    public bool QuadraticMinusOne { get; }

    internal SOEvenCharacterTerm(LaurentPolynomial coefficient, SpDeterminantPower[][] arguments,
        SpQuadraticPower[] quadratic, bool minusOne) =>
        (Coefficient, Arguments, QuadraticPowers, QuadraticMinusOne) = (coefficient,
            Array.AsReadOnly(arguments.Select(Array.AsReadOnly).ToArray()), Array.AsReadOnly(quadratic), minusOne);

    // Only the coefficient changes. Both branches can retain the immutable
    // determinant arguments and fixed powers collected by the SO expression.
    private SOEvenCharacterTerm(SOEvenCharacterTerm source, int residue) =>
        (Coefficient, Arguments, QuadraticPowers, QuadraticMinusOne) =
            (residue == 3 ? -source.Coefficient : source.Coefficient, source.Arguments, source.QuadraticPowers, false);

    internal SOEvenCharacterTerm AtResidue(int residue) => QuadraticMinusOne ? new(this, residue) : this;
}

/// <summary>One residue case of the even-SO ordinary expression.</summary>
public sealed class SOEvenCharacterBranch
{
    /// <summary>Residue 1 or 3 of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Ordered terms with the quadratic sign of −1 resolved.</summary>
    public IReadOnlyList<SOEvenCharacterTerm> Terms { get; }
    internal SOEvenCharacterBranch(int residue, IEnumerable<SOEvenCharacterTerm> terms) =>
        (QMod4, Terms) = (residue, Array.AsReadOnly(terms.Select(t => t.AtResidue(residue)).ToArray()));
}
