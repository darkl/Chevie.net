using System.Numerics;

namespace Chevie;

/// <summary>One selected GO/GSO ordinary expression retaining native family identities.</summary>
public sealed class GOOddSelectedExpression
{
    /// <summary>Selected SO/scalar ordinary family.</summary>
    public GOOddCharacterFamily Character { get; }
    /// <summary>Selected scalar-chart class family.</summary>
    public GOOddClassFamily Class { get; }
    /// <summary>Complete supplied-class scalar expression.</summary>
    public GOOddCharacterExpression Native { get; }
    /// <summary>Required odd field residue.</summary>
    public int QMod4 => Native.QMod4;
    /// <summary>Positive generic degree.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete native ordered terms.</summary>
    public IReadOnlyList<SOOddCharacterTerm> Terms => Native.Terms;
    internal GOOddSelectedExpression(GOOddCharacterFamily row, GOOddClassFamily column, int residue, int budget)
    {
        (Character, Class) = (row, column); Native = new(row, column.Class, residue, budget);
    }
    /// <summary>Validates original chart marks and evaluates all terms.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly Class.Inputs, including the actual scalar c.</param>
    /// <param name="exponents">SO starts with scalar last.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) => Native.Specialize(fieldSize, eigenvalues, exponents);
}

/// <summary>An ordered term window with complete selected GO/GSO metadata.</summary>
/// <param name="Character">Native ordinary family.</param>
/// <param name="Class">Native scalar-chart class family.</param>
/// <param name="QMod4">Required odd field residue.</param>
/// <param name="Terms">Requested complete-expression window.</param>
public sealed record GOOddExpressionPage(GOOddCharacterFamily Character, GOOddClassFamily Class, int QMod4,
    OrdinaryPage<SOOddCharacterTerm> Terms)
{
    /// <summary>Positive generic degree, independent of the requested window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

/// <summary>An immutable valid marked ordinary GO/GSO pair in the scalar-times-SO chart.</summary>
public sealed class GOOddRepresentative
{
    internal GOOddMarkedPoint Point { get; }
    /// <summary>Native character family, including its scalar coordinate.</summary>
    public GOOddCharacterFamily Character { get; }
    /// <summary>Native class family with its rational SO labels.</summary>
    public GOOddClassFamily Class { get; }
    /// <summary>Validated field size.</summary>
    public BigInteger FieldSize => Point.FieldSize;
    /// <summary>Copied exact original chart turns.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Point.Values;
    /// <summary>Copied unreduced SO and scalar exponents.</summary>
    public IReadOnlyList<BigInteger> Exponents => Point.Digits;
    internal GOOddRepresentative(GOOddCharacterFamily row, GOOddClassFamily column, int residue, BigInteger q,
        IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits)
    {
        (Character, Class) = (row, column); Point = GOOddMarkedPoint.Create(row, column.Class, residue, q, values, digits);
    }
}
