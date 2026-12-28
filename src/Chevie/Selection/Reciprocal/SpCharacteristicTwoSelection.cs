using System.Numerics;

namespace Chevie;

public sealed partial class SpCharacteristicTwoCharacterSelector
{
    private readonly LastExpression<(string Row, string Column, int Budget), SpCharacteristicTwoSelectedExpression> previous = new();

    /// <summary>Localizes a selected row on an arbitrary supplied characteristic-two Jordan profile.</summary>
    /// <param name="characterId">Native row ID in this selector.</param>
    /// <param name="label">Supplied class in the same defining dimension.</param>
    /// <param name="maximumTerms">Positive budget for the complete torus/Fourier expansion.</param>
    public SpCharacteristicTwoCharacterExpression Expression(string characterId, SpCharacteristicTwoJordanClass label,
        int maximumTerms = 100_000) => new(Character(characterId), label, maximumTerms);

    /// <summary>Prepares the complete ordinary expression for native row and class IDs.</summary>
    /// <param name="characterId">Native row ID.</param>
    /// <param name="classId">Native class ID, retaining its epsilon and rational markings.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion, independently of paging.</param>
    public SpCharacteristicTwoSelectedExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId); var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(row, column, maximumTerms));
    }

    /// <summary>Pages the complete ordered symbolic terms while preserving both native identities.</summary>
    /// <param name="characterId">Native character ID.</param>
    /// <param name="classId">Native class ID.</param>
    /// <param name="offset">Nonnegative term offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size.</param>
    /// <param name="maximumTerms">Budget for the complete expansion, including terms outside the page.</param>
    public SpCharacteristicTwoExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var selected = Expression(characterId, classId, maximumTerms);
        return new(selected.Character, selected.Class, window.Read(selected.Terms));
    }

    /// <summary>Copies and validates a marked character/class pair without expanding its value.</summary>
    /// <param name="characterId">Native character ID.</param>
    /// <param name="classId">Native epsilon/rational class ID.</param>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, with rational turns.</param>
    /// <param name="exponents">One integer per Character.Inputs coordinate.</param>
    public SpCharacteristicTwoRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);

    /// <summary>Validates and evaluates the complete selected expression at supplied exact marks.</summary>
    /// <param name="characterId">Native character ID.</param>
    /// <param name="classId">Native class ID.</param>
    /// <param name="fieldSize">Power of two, independently of conductor limits.</param>
    /// <param name="eigenvalues">Case-sensitive class turns in Inputs order.</param>
    /// <param name="exponents">Free determinant starts in Character.Inputs order.</param>
    /// <param name="maximumTerms">Positive budget for the complete symbolic expression.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays an immutable marked point in this or an identically scoped reopened selector.</summary>
    /// <param name="point">Validated native character/class pair and field.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        SpCharacteristicTwoRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).Native.SpecializeValidated(point.Point);
    }
}
