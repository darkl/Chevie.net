using System.Numerics;

namespace Chevie;

/// <summary>A selected characteristic-two GSp expression with immutable native family identities.</summary>
public sealed class GSpCharacteristicTwoSelectedExpression
{
    /// <summary>Selected ordinary row, including its independent multiplier coordinate.</summary>
    public GSpCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Selected marked GSp class family.</summary>
    public GSpCharacteristicTwoClassFamily Class { get; }
    /// <summary>Supplied-class expression with exact original multiplier arguments.</summary>
    public GSpCharacteristicTwoCharacterExpression Native { get; }
    /// <summary>Positive degree, independent of term windows.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete native ordered terms.</summary>
    public IReadOnlyList<GSpCharacterTerm> Terms => Native.Terms;
    internal GSpCharacteristicTwoSelectedExpression(GSpCharacteristicTwoCharacterFamily row,
        GSpCharacteristicTwoClassFamily column, int budget)
    {
        (Character, Class) = (row, column);
        Native = new(row, column.Class, budget);
    }
    /// <summary>Validates original marked inputs and evaluates all terms.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Original class Inputs names, as rational turns.</param>
    /// <param name="exponents">Free determinant starts followed by omega.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        Native.Specialize(fieldSize, eigenvalues, exponents);
}

/// <summary>One ordered term page with complete native characteristic-two GSp family metadata.</summary>
/// <param name="Character">Selected ordinary family.</param>
/// <param name="Class">Selected epsilon/rational class family.</param>
/// <param name="Terms">Requested complete-expression window.</param>
public sealed record GSpCharacteristicTwoExpressionPage(GSpCharacteristicTwoCharacterFamily Character,
    GSpCharacteristicTwoClassFamily Class, OrdinaryPage<GSpCharacterTerm> Terms)
{
    /// <summary>Positive row degree, independent of the requested window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

/// <summary>An immutable valid ordinary GSp character/class pair in characteristic two.</summary>
public sealed class GSpCharacteristicTwoRepresentative
{
    internal GSpCharacteristicTwoPoint Point { get; }
    /// <summary>Native character family.</summary>
    public GSpCharacteristicTwoCharacterFamily Character { get; }
    /// <summary>Native class family and multiplier chart.</summary>
    public GSpCharacteristicTwoClassFamily Class { get; }
    /// <summary>Validated arbitrary-precision power of two.</summary>
    public BigInteger FieldSize => Point.FieldSize;
    /// <summary>Copied original class turns, including the multiplier.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Point.Values;
    /// <summary>Copied unreduced free determinant and omega exponents.</summary>
    public IReadOnlyList<BigInteger> Exponents => Point.Digits;
    internal GSpCharacteristicTwoRepresentative(GSpCharacteristicTwoCharacterFamily row,
        GSpCharacteristicTwoClassFamily column, BigInteger q, IReadOnlyDictionary<string, Rational> values,
        IReadOnlyList<BigInteger> digits)
    {
        (Character, Class) = (row, column);
        Point = GSpCharacteristicTwoPoint.Create(row, column.Class, q, values, digits);
    }
}
