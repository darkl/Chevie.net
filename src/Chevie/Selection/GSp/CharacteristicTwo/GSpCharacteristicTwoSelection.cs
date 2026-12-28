using System.Numerics;

namespace Chevie;

public sealed partial class GSpCharacteristicTwoCharacterSelector
{
    private readonly LastExpression<(string Row, string Column, int Budget), GSpCharacteristicTwoSelectedExpression> previous = new();

    /// <summary>Localizes a selected row on an arbitrary supplied characteristic-two GSp profile.</summary>
    /// <param name="characterId">Native character ID in this rank.</param>
    /// <param name="label">Supplied fixed-multiplier Jordan profile in the same dimension.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    public GSpCharacteristicTwoCharacterExpression Expression(string characterId, GSpCharacteristicTwoJordanClass label,
        int maximumTerms = 100_000) => new(Character(characterId), label, maximumTerms);

    /// <summary>Prepares a complete symbolic value for native character and class identities.</summary>
    /// <param name="characterId">Native character ID.</param><param name="classId">Native class ID.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    public GSpCharacteristicTwoSelectedExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId); var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(row, column, maximumTerms));
    }
    /// <summary>Pages the native ordered terms, retaining the selected row and marked class.</summary>
    /// <param name="characterId">Native row ID.</param><param name="classId">Native class ID.</param>
    /// <param name="offset">Nonnegative term offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size.</param>
    /// <param name="maximumTerms">Budget for the full expansion, including terms outside this page.</param>
    public GSpCharacteristicTwoExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var full = Expression(characterId, classId, maximumTerms);
        return new(full.Character, full.Class, window.Read(full.Terms));
    }
    /// <summary>Copies and validates a marked pair without expanding character values.</summary>
    /// <param name="characterId">Native ordinary row ID.</param><param name="classId">Native marked class ID.</param>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly Class.Inputs, with original multiplier and eigenvalue turns.</param>
    /// <param name="exponents">Unreduced starts in Character.Inputs order, omega last.</param>
    public GSpCharacteristicTwoRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);

    /// <summary>Validates and evaluates the complete selected value at supplied marks.</summary>
    /// <param name="characterId">Native row ID.</param><param name="classId">Native class ID.</param>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Original Class.Inputs turns; no independent square-root mark is supplied.</param>
    /// <param name="exponents">Free determinant starts with omega last.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays an immutable point in this or an identically scoped reopened selector.</summary>
    /// <param name="point">Validated native marked character/class pair.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        GSpCharacteristicTwoRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).Native.SpecializeValidated(point.Point);
    }
}
