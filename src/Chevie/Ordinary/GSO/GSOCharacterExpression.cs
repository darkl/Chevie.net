using System.Numerics;

namespace Chevie;

/// <summary>One exact GSO ordinary coefficient with formal determinant, multiplier and fixed spin-lift powers.</summary>
public sealed class GSOCharacterTerm
{
    /// <summary>Exact polynomial coefficient with the catalog's odd residue sign resolved.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>Formal arguments in free determinant order with the actual multiplier last.</summary>
    public IReadOnlyList<CharacterArgument> Arguments { get; }
    /// <summary>Fixed polynomial powers, retaining their native order and normalization.</summary>
    public IReadOnlyList<GSpCharacterPower> Powers { get; }
    internal GSOCharacterTerm(LaurentPolynomial coefficient, CharacterArgument[] arguments, GSpCharacterPower[] powers) =>
        (Coefficient, Arguments, Powers) = (coefficient, Array.AsReadOnly(arguments), Array.AsReadOnly(powers));
}

/// <summary>Exact odd-field GSO ordinary values on a supplied intrinsically marked Jordan class.</summary>
/// <remarks>Both multiplier branches use the existing SO/Green providers. Quadratic returns
/// retain the proper orientation, exact exchange sign and nonuniform spin-lift corrections.</remarks>
public sealed class GSOCharacterExpression
{
    private readonly GSOCharacterCatalog catalog;
    /// <summary>Native ordinary row, including its connected extension and SO restriction.</summary>
    public GSOCharacterFamily Character { get; }
    /// <summary>Supplied fixed-multiplier class with its coupled rational marks.</summary>
    public GSOJordanClass Class { get; }
    /// <summary>Required odd residue modulo four.</summary>
    public int QMod4 => catalog.QMod4;
    /// <summary>Positive generic irreducible degree.</summary>
    public LaurentPolynomial Degree => Character.Degree;
    /// <summary>Native ordered nonzero terms with exact coefficients and argument trees.</summary>
    public IReadOnlyList<GSOCharacterTerm> Terms { get; }
    /// <summary>Case-sensitive class inputs: mu, c, then x1, x2, …</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Variables => Class.Inputs;

    internal GSOCharacterExpression(GSOCharacterCatalog catalog, GSOCharacterFamily row, GSOJordanClass label, int budget)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentOutOfRangeException.ThrowIfLessThan(budget, 1);
        if (catalog.Dimension != label.Catalog.Dimension || catalog.WittSign != label.Catalog.WittSign ||
            catalog.QMod4 != label.Catalog.QMod4)
            throw new ArgumentException("The supplied class must have the same dimension, Witt form and odd residue.", nameof(label));
        (this.catalog, Character, Class) = (catalog, row, label);
        Terms = GSOValueLocalization.Compute(row, label, catalog.QMod4, budget);
    }

    /// <summary>Checks both marked domains, including an empty formal value.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Exactly Variables, as original rational multiplicative turns.</param>
    /// <param name="exponents">Unreduced determinant starts followed by omega.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = GSOMarkedPoint.Create(catalog, Character, Class, fieldSize, eigenvalues, exponents);

    /// <summary>Specializes every coefficient and coupled formal phase using exact cyclotomic arithmetic.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named class turns in Variables order and scope.</param>
    /// <param name="exponents">Original integer marks in Character.Inputs order, omega last.</param>
    /// <returns>Integral positive degree, exact value and ordered contributions.</returns>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(GSOMarkedPoint.Create(catalog, Character, Class, fieldSize, eigenvalues, exponents));

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(GSOMarkedPoint point)
    {
        point.RequireScope(Character, Class);
        var pairing = new CharacterPhases(point.FieldSize);
        Rational Phase(GSOCharacterTerm term)
        {
            var phase = Rational.Zero;
            for (var i = 0; i < term.Arguments.Count; i++)
                phase += CharacterArguments.Phase(term.Arguments[i], point.Values, point.FieldSize) * point.Digits[i];
            foreach (var p in term.Powers)
                phase += CharacterArguments.Phase(p.Argument, point.Values, point.FieldSize) * p.Exponent.Evaluate(point.FieldSize);
            return phase;
        }
        return pairing.Sum(Degree, Terms.Select(t => (t.Coefficient, Phase(t))),
            static (coefficient, theta) => new SpCharacterContribution(coefficient, theta));
    }
}
