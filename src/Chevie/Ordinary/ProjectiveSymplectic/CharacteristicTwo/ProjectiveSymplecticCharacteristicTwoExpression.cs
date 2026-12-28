using System.Numerics;

namespace Chevie;

/// <summary>An exact ordinary character expression on a supplied characteristic-two quotient Jordan profile.</summary>
/// <remarks>PSp uses multiplier-one lifts. PGSp uses g/sqrt(mu) and the unique center-trivial
/// GSp extension omega=0. Both preserve nonprincipal terms and native rational labels.</remarks>
public sealed class ProjectiveSymplecticCharacteristicTwoExpression
{
    /// <summary>Selected ordered ordinary character family.</summary>
    public ProjectiveSymplecticCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Supplied intrinsic quotient profile and its original lift chart.</summary>
    public ProjectiveSymplecticCharacteristicTwoJordanClass Class { get; }
    /// <summary>Positive generic degree.</summary>
    public LaurentPolynomial Degree { get; }
    /// <summary>Complete native ordered terms, with free determinant arguments only.</summary>
    public IReadOnlyList<GSpCharacterTerm> Terms { get; }
    /// <summary>Exactly the original class input names and containing degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Variables => Class.Inputs;
    internal ProjectiveSymplecticCharacteristicTwoExpression(ProjectiveSymplecticCharacteristicTwoCharacterFamily row,
        ProjectiveSymplecticCharacteristicTwoJordanClass label, int budget)
    {
        RequireQuotient(row, label); (Character, Class) = (row, label);
        (Degree, Terms) = GSpCharacteristicTwoArguments.Expand(row.Lift.Isometry, label.Lift, budget, includeMultiplier: false);
    }
    private static void RequireQuotient(ProjectiveSymplecticCharacteristicTwoCharacterFamily row,
        ProjectiveSymplecticCharacteristicTwoJordanClass label)
    {
        ArgumentNullException.ThrowIfNull(label);
        if (row.Quotient != label.Quotient) throw new ArgumentException("The class uses another quotient lift convention.", nameof(label));
    }
    internal static GSpCharacteristicTwoPoint Mark(ProjectiveSymplecticCharacteristicTwoCharacterFamily row,
        ProjectiveSymplecticCharacteristicTwoJordanClass label, BigInteger q, IReadOnlyDictionary<string, Rational> values,
        IReadOnlyList<BigInteger> exponents)
    {
        RequireQuotient(row, label); ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        if (digits.Length != row.Inputs.Count) throw new ArgumentException("Supply only the free determinant starts; omega is fixed to zero.", nameof(exponents));
        return GSpCharacteristicTwoPoint.Create(row.Lift, label.Lift, q, values, [.. digits, BigInteger.Zero]);
    }
    /// <summary>Validates the original marked class and free determinant exponents.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly Variables, with original rational turns.</param>
    /// <param name="exponents">Unreduced free determinant starts; no omega coordinate.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = Mark(Character, Class, fieldSize, eigenvalues, exponents);
    /// <summary>Evaluates every ordered term after checking both marked domains.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two, independently of conductor size.</param>
    /// <param name="eigenvalues">Exactly Variables, including mu only for the adjoint lift.</param>
    /// <param name="exponents">Free starts in Character.Inputs order, without omega.</param>
    /// <returns>Integral degree, exact cyclotomic value and all ordered contributions.</returns>
    /// <exception cref="ArgumentException">A field, name, count, period or disjointness condition fails.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(Mark(Character, Class, fieldSize, eigenvalues, exponents));
    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(GSpCharacteristicTwoPoint point)
    {
        point.RequireScope(Character.Lift, Class.Lift);
        return GSpCharacteristicTwoCharacterExpression.SpecializeTerms(Degree, Terms, point);
    }
}
