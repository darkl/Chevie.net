using System.Numerics;

namespace Chevie;

/// <summary>Exact ordinary values in the odd-dimensional GO/GSO chart g=c h.</summary>
/// <remarks>The complete SO Fourier/Green expression is reused, with the actual scalar c
/// appended as the final independent character argument. No multiplier root is selected.</remarks>
public sealed class GOOddCharacterExpression
{
    /// <summary>Selected SO family and scalar character coordinate.</summary>
    public GOOddCharacterFamily Character { get; }
    /// <summary>Supplied SO Jordan profile h and scalar chart c.</summary>
    public GOOddJordanClass Class { get; }
    /// <summary>Required odd field residue modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Underlying full SO expression, before selecting the residue and scalar phase.</summary>
    public SOOddCharacterExpression Orthogonal { get; }
    /// <summary>Positive generic SO degree, independent of the scalar character.</summary>
    public LaurentPolynomial Degree => Orthogonal.Degree;
    /// <summary>Complete terms in native encounter order, with scalar as the final coordinate.</summary>
    public IReadOnlyList<SOOddCharacterTerm> Terms { get; }
    /// <summary>Exactly the SO class names followed by c.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Variables => Class.Inputs;
    internal GOOddCharacterExpression(GOOddCharacterFamily row, GOOddJordanClass label, int residue, int budget)
    {
        ArgumentNullException.ThrowIfNull(label);
        if (label.Dimension / 2 != row.Rank) throw new ArgumentException("Character and class vector dimensions must agree.", nameof(label));
        (Character, Class, QMod4) = (row, label, residue);
        Orthogonal = new(label.OrthogonalClass, row.Factors, Residual(row.PositiveSymbol), Residual(row.NegativeSymbol),
            maximumTerms: budget);
        var scalar = new SpDeterminantPower(label.ScalarName, 1, 0, null, null, null, false, 1);
        Terms = Array.AsReadOnly(Orthogonal.Terms.Select(t => new SOOddCharacterTerm(
            residue == 3 && t.QuadraticMinusOne ? -t.Coefficient : t.Coefficient,
            [.. t.Arguments.Select(a => a.ToArray()), new[] { scalar }], t.QuadraticPowers.ToArray(), false)).ToArray());
    }
    private static SpResidualCharacter? Residual(ReciprocalSymbol? symbol) =>
        symbol is null || symbol.Rank == 0 ? null : new(symbol.Rank, symbol.Index);
    /// <summary>Checks SO marks, the actual scalar period and all character inputs without evaluating roots.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly Variables, with rational turns for h and c.</param>
    /// <param name="exponents">Free SO determinant starts followed by the scalar character exponent.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = GOOddMarkedPoint.Create(Character, Class, QMod4, fieldSize, eigenvalues, exponents);
    /// <summary>Validates both marked domains and specializes every native term exactly.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4; characteristic must fit 2^53−1.</param>
    /// <param name="eigenvalues">Case-sensitive SO variable names followed by c, as rational turns.</param>
    /// <param name="exponents">Unreduced SO starts followed by the independent scalar exponent.</param>
    /// <returns>Integral degree, exact cyclotomic value and all ordered contributions.</returns>
    /// <exception cref="ArgumentException">A field, name, count, scalar period or reciprocal-orbit condition fails.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(GOOddMarkedPoint.Create(Character, Class, QMod4, fieldSize, eigenvalues, exponents));
    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(GOOddMarkedPoint point)
    {
        point.RequireScope(Character, Class, QMod4);
        var pairing = new SpSpecialization(Variables.Select(v => v.Name), point.FieldSize, point.Phases, point.Digits);
        return pairing.Sum(Degree, Terms.Select(t => (t.Coefficient,
            pairing.DeterminantPhase(t.Arguments) + pairing.QuadraticPhase(t.QuadraticPowers))));
    }
}
