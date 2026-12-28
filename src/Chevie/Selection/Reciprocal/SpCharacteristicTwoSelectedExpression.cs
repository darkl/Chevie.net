using System.Numerics;

namespace Chevie;

/// <summary>A selected characteristic-two ordinary Sp expression with native character and class identities.</summary>
public sealed class SpCharacteristicTwoSelectedExpression
{
    /// <summary>Selected ordinary family with its positive symbol and free determinant marks.</summary>
    public SpCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Selected epsilon/rational class family and replay ID.</summary>
    public SpCharacteristicTwoClassFamily Class { get; }
    /// <summary>Complete supplied-class expression computed by the shared Sp engine.</summary>
    public SpCharacteristicTwoCharacterExpression Native { get; }
    /// <summary>Positive degree independent of term windows.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete native ordered exact terms.</summary>
    public IReadOnlyList<SpCharacterTerm> Terms => Native.Terms;
    internal SpCharacteristicTwoSelectedExpression(SpCharacteristicTwoCharacterFamily row,
        SpCharacteristicTwoClassFamily column, int budget)
    {
        (Character, Class) = (row, column);
        Native = new(row, column.Class, budget);
    }

    /// <summary>Validates both marked domains and evaluates every term.</summary>
    /// <param name="fieldSize">Power of two of arbitrary precision.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, as rational turns.</param>
    /// <param name="exponents">Unreduced free starts in Character.Inputs order.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        Native.Specialize(fieldSize, eigenvalues, exponents);
}

/// <summary>One native ordered term window with complete characteristic-two Sp family metadata.</summary>
/// <param name="Character">Selected ordinary row and its exact domain.</param>
/// <param name="Class">Selected class retaining epsilon and component markings.</param>
/// <param name="Terms">Requested complete-expression term window.</param>
public sealed record SpCharacteristicTwoExpressionPage(SpCharacteristicTwoCharacterFamily Character,
    SpCharacteristicTwoClassFamily Class, OrdinaryPage<SpCharacterTerm> Terms)
{
    /// <summary>Positive degree of the selected row, independent of the window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

/// <summary>An immutable valid marked characteristic-two ordinary Sp character/class pair.</summary>
public sealed class SpCharacteristicTwoRepresentative
{
    internal SpCharacteristicTwoPoint Point { get; }
    /// <summary>Selected row and native replay identity.</summary>
    public SpCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Selected class, including its epsilon and rational markings.</summary>
    public SpCharacteristicTwoClassFamily Class { get; }
    /// <summary>Validated power of two, of arbitrary precision.</summary>
    public BigInteger FieldSize => Point.FieldSize;
    /// <summary>Copied case-sensitive class turns.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Point.Values;
    /// <summary>Copied unreduced determinant starts.</summary>
    public IReadOnlyList<BigInteger> Exponents => Point.Digits;
    internal SpCharacteristicTwoRepresentative(SpCharacteristicTwoCharacterFamily row, SpCharacteristicTwoClassFamily column,
        BigInteger q, IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits)
    {
        (Character, Class) = (row, column);
        Point = SpCharacteristicTwoPoint.Create(row, column.Class, q, values, digits);
    }
}
