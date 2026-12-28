using System.Numerics;

namespace Chevie;

/// <summary>A characteristic-two quotient expression retaining both native selected identities.</summary>
public sealed class ProjectiveSymplecticCharacteristicTwoSelectedExpression
{
    /// <summary>Selected ordinary family.</summary>
    public ProjectiveSymplecticCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Selected intrinsically marked class family.</summary>
    public ProjectiveSymplecticCharacteristicTwoClassFamily Class { get; }
    /// <summary>Complete supplied-profile expression.</summary>
    public ProjectiveSymplecticCharacteristicTwoExpression Native { get; }
    /// <summary>Positive generic row degree.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete native ordered terms.</summary>
    public IReadOnlyList<GSpCharacterTerm> Terms => Native.Terms;
    internal ProjectiveSymplecticCharacteristicTwoSelectedExpression(ProjectiveSymplecticCharacteristicTwoCharacterFamily row,
        ProjectiveSymplecticCharacteristicTwoClassFamily column, int budget)
    {
        (Character, Class) = (row, column); Native = new(row, column.Class, budget);
    }
    /// <summary>Validates original lift marks and evaluates every term.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly Class.Inputs, with original rational turns.</param>
    /// <param name="exponents">Free determinant starts only.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) => Native.Specialize(fieldSize, eigenvalues, exponents);
}

/// <summary>One native ordered expression window with complete quotient family metadata.</summary>
/// <param name="Character">Selected ordinary character family.</param>
/// <param name="Class">Selected marked class family.</param>
/// <param name="Terms">Requested complete-expression term window.</param>
public sealed record ProjectiveSymplecticCharacteristicTwoExpressionPage(ProjectiveSymplecticCharacteristicTwoCharacterFamily Character,
    ProjectiveSymplecticCharacteristicTwoClassFamily Class, OrdinaryPage<GSpCharacterTerm> Terms)
{
    /// <summary>Positive generic degree, independently of the window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

/// <summary>An immutable valid marked ordinary character/class pair of a characteristic-two quotient.</summary>
public sealed class ProjectiveSymplecticCharacteristicTwoRepresentative
{
    internal GSpCharacteristicTwoPoint Point { get; }
    /// <summary>Native character family and quotient identity.</summary>
    public ProjectiveSymplecticCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Native class family and lift chart.</summary>
    public ProjectiveSymplecticCharacteristicTwoClassFamily Class { get; }
    /// <summary>Validated power of two.</summary>
    public BigInteger FieldSize => Point.FieldSize;
    /// <summary>Copied original marked class turns.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Point.Values;
    /// <summary>Copied free determinant starts, without omega.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }
    internal ProjectiveSymplecticCharacteristicTwoRepresentative(ProjectiveSymplecticCharacteristicTwoCharacterFamily row,
        ProjectiveSymplecticCharacteristicTwoClassFamily column, BigInteger q, IReadOnlyDictionary<string, Rational> values,
        IReadOnlyList<BigInteger> digits)
    {
        (Character, Class) = (row, column);
        Point = ProjectiveSymplecticCharacteristicTwoExpression.Mark(row, column.Class, q, values, digits);
        Exponents = Array.AsReadOnly(Point.Digits.Take(row.Inputs.Count).ToArray());
    }
}
