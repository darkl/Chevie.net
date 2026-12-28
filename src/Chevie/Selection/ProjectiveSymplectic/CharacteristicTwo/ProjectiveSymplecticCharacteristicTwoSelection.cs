using System.Numerics;

namespace Chevie;

public sealed partial class ProjectiveSymplecticCharacteristicTwoSelector
{
    private readonly LastExpression<(string Row, string Column, int Budget), ProjectiveSymplecticCharacteristicTwoSelectedExpression> previous = new();
    /// <summary>Localizes a selected row on an arbitrary supplied quotient profile.</summary>
    /// <param name="characterId">Native ordinary character ID.</param>
    /// <param name="label">Supplied profile in this quotient convention and dimension.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public ProjectiveSymplecticCharacteristicTwoExpression Expression(string characterId,
        ProjectiveSymplecticCharacteristicTwoJordanClass label, int maximumTerms = 100_000) => new(Character(characterId), label, maximumTerms);
    /// <summary>Prepares the complete ordinary expression for native row and class identities.</summary>
    /// <param name="characterId">Native character ID.</param><param name="classId">Native marked class ID.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public ProjectiveSymplecticCharacteristicTwoSelectedExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId); var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(row, column, maximumTerms));
    }
    /// <summary>Pages the complete native ordered terms while retaining the selected identities.</summary>
    /// <param name="characterId">Native ordinary row ID.</param><param name="classId">Native class ID.</param>
    /// <param name="offset">Nonnegative term offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size.</param><param name="maximumTerms">Complete-expansion budget, independent of the window.</param>
    public ProjectiveSymplecticCharacteristicTwoExpressionPage ExpressionPage(string characterId, string classId,
        int offset = 0, int limit = 32, int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit); var full = Expression(characterId, classId, maximumTerms);
        return new(full.Character, full.Class, window.Read(full.Terms));
    }
    /// <summary>Copies and validates a marked pair without expanding values.</summary>
    /// <param name="characterId">Native ordinary row ID.</param><param name="classId">Native marked class ID.</param>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly Class.Inputs; PGSp retains mu and PSp omits it.</param>
    /// <param name="exponents">Unreduced free determinant starts, without omega.</param>
    public ProjectiveSymplecticCharacteristicTwoRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);
    /// <summary>Validates and evaluates a complete selected ordinary value.</summary>
    /// <param name="characterId">Native ordinary row ID.</param><param name="classId">Native marked class ID.</param>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param><param name="eigenvalues">Original lift turns in Class.Inputs.</param>
    /// <param name="exponents">Free determinant starts in Character.Inputs order.</param>
    /// <param name="maximumTerms">Positive budget for all terms, including those outside any requested page.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(string characterId, string classId,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);
    /// <summary>Replays an immutable marked point in this or an identically scoped reopened selector.</summary>
    /// <param name="point">Validated native quotient pair.</param><param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        ProjectiveSymplecticCharacteristicTwoRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).Native.SpecializeValidated(point.Point);
    }
}
