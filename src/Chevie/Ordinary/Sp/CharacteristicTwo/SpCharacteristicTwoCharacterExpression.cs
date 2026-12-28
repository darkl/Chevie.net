using System.Numerics;

namespace Chevie;

/// <summary>Exact ordinary Sp values on a supplied characteristic-two Jordan profile.</summary>
/// <remarks>All coefficients are rational polynomials. The unique fixed space retains its
/// epsilon and rational-component labels, including nonprincipal Springer contributions.</remarks>
public sealed class SpCharacteristicTwoCharacterExpression
{
    /// <summary>Selected ordinary family, positive fixed symbol and free determinant coordinates.</summary>
    public SpCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Supplied canonical Jordan profile in characteristic two.</summary>
    public SpCharacteristicTwoJordanClass Class { get; }
    /// <summary>Positive generic degree in q.</summary>
    public LaurentPolynomial Degree { get; }
    /// <summary>Complete native ordered coefficients and formal determinant arguments.</summary>
    public IReadOnlyList<SpCharacterTerm> Terms { get; }
    /// <summary>Exactly the case-sensitive class variable names and containing field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Variables { get; }

    internal SpCharacteristicTwoCharacterExpression(SpCharacteristicTwoCharacterFamily row,
        SpCharacteristicTwoJordanClass label, int maximumTerms)
    {
        var (factors, residual, sign) = Domain(row, label, maximumTerms);
        (Character, Class) = (row, label);
        Variables = Array.AsReadOnly(label.Primary.Select(p => (p.Orbit, p.Block.FieldDegree)).ToArray());
        (Degree, Terms) = SpLeviExpansion.Compute(label, factors, residual, sign, maximumTerms);
    }

    internal static (IReadOnlyList<SpCharacterFactor> Factors, SpResidualCharacter? Residual, int Sign) Domain(
        SpCharacteristicTwoCharacterFamily row, SpCharacteristicTwoJordanClass label, int maximumTerms)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var fixedRank = row.PositiveSymbol.Rank;
        if (fixedRank + row.Orbits.Sum(o => (long)o.Degree * o.Partition.Sum()) != label.Dimension / 2)
            throw new ArgumentException("Character and class dimensions must agree.", nameof(label));
        var residual = fixedRank == 0 ? null : new SpResidualCharacter(fixedRank, row.PositiveSymbol.Index);
        var (factors, sign) = SpCharacterDomain.LinearFactors(row.Orbits.Select(o =>
            new SpCharacterFactor(o.Name, o.Degree, o.Sign, o.Partition.ToArray())).ToArray(), label.Dimension / 2 - fixedRank);
        return (factors, residual, sign);
    }

    /// <summary>Checks the field, exact names and full disjoint class/character orbits without evaluating roots of unity.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly the names in Variables, with rational turns modulo one.</param>
    /// <param name="exponents">Unreduced integers in Character.Inputs order.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = SpCharacteristicTwoPoint.Create(Character, Class, fieldSize, eigenvalues, exponents);

    /// <summary>Evaluates every exact coefficient and paired determinant phase at valid supplied marks.</summary>
    /// <param name="fieldSize">Power of two of arbitrary precision, independently of cyclotomic conductor size.</param>
    /// <param name="eigenvalues">Exactly the class Variables names, with rational turns.</param>
    /// <param name="exponents">One free determinant start per Character.Inputs coordinate.</param>
    /// <returns>The integral degree, exact cyclotomic value and contributions in complete term order.</returns>
    /// <exception cref="ArgumentException">A field, name, period, count or disjointness condition fails.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(SpCharacteristicTwoPoint.Create(Character, Class, fieldSize, eigenvalues, exponents));

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(
        SpCharacteristicTwoPoint point)
    {
        if (point.CharacterId != Character.Id || point.ClassName != Class.TypeName)
            throw new ArgumentException("The validated marks belong to another character or class profile.", nameof(point));
        var marks = new SpSpecialization(Class.Primary.Select(p => p.Orbit), point.FieldSize, point.Phases, point.Digits);
        return marks.Sum(Degree, Terms.Select(t => (t.Coefficient, marks.DeterminantPhase(t.Arguments))));
    }
}
