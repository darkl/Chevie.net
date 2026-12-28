using System.Numerics;

namespace Chevie;

/// <summary>Exact characteristic-two GSp ordinary values on a supplied marked Jordan profile.</summary>
/// <remarks>The complete Sp expression is reused on g/sqrt(mu). Each free determinant
/// sees the normalized isometry, and the final independent omega sees the original mu.</remarks>
public sealed class GSpCharacteristicTwoCharacterExpression
{
    /// <summary>Selected ordinary family with omega as its final input.</summary>
    public GSpCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Supplied original Jordan profile and multiplier chart.</summary>
    public GSpCharacteristicTwoJordanClass Class { get; }
    /// <summary>Positive generic degree, unchanged by the multiplier character.</summary>
    public LaurentPolynomial Degree { get; }
    /// <summary>Complete native ordered exact terms, with the original mu as final argument.</summary>
    public IReadOnlyList<GSpCharacterTerm> Terms { get; }
    /// <summary>Exactly the original class input names and containing degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Variables => Class.Inputs;
    internal GSpCharacteristicTwoCharacterExpression(GSpCharacteristicTwoCharacterFamily row,
        GSpCharacteristicTwoJordanClass label, int budget)
    {
        ArgumentNullException.ThrowIfNull(label);
        (Character, Class) = (row, label);
        (Degree, Terms) = GSpCharacteristicTwoArguments.Expand(row, label, budget);
    }

    /// <summary>Validates original multiplier/class turns and every free determinant exponent.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly Variables names, with rational turns.</param>
    /// <param name="exponents">Free determinant starts followed by omega, in Character.Inputs order.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = GSpCharacteristicTwoPoint.Create(Character, Class, fieldSize, eigenvalues, exponents);

    /// <summary>Specializes the full expression after checking both independent marked domains.</summary>
    /// <param name="fieldSize">Power of two of arbitrary precision, independently of conductor limits.</param>
    /// <param name="eigenvalues">Exactly Variables, with original multiplier and eigenvalue turns.</param>
    /// <param name="exponents">Unreduced determinant starts, with omega last.</param>
    /// <returns>Integral degree, exact cyclotomic value and every native ordered contribution.</returns>
    /// <exception cref="ArgumentException">A name, return, period or disjointness condition fails.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(GSpCharacteristicTwoPoint.Create(Character, Class, fieldSize, eigenvalues, exponents));

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(GSpCharacteristicTwoPoint point)
    {
        point.RequireScope(Character, Class);
        return SpecializeTerms(Degree, Terms, point);
    }

    internal static (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeTerms(
        LaurentPolynomial degree, IReadOnlyList<GSpCharacterTerm> terms, GSpCharacteristicTwoPoint point)
    {
        var phases = new CharacterPhases(point.FieldSize);
        return phases.Sum(degree, terms.Select(term =>
        {
            var turn = Rational.Zero;
            for (var i = 0; i < term.Arguments.Count; i++)
                turn += CharacterArguments.Phase(term.Arguments[i], point.Values, point.FieldSize) * point.Digits[i];
            return (term.Coefficient, turn);
        }), static (coefficient, theta) => new SpCharacterContribution(coefficient, theta));
    }
}
