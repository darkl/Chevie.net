using System.Numerics;

namespace Chevie;

public sealed partial class GOOddCharacterSelector
{
    private readonly LastExpression<(string Row, string Column, int Budget), GOOddSelectedExpression> previous = new();
    /// <summary>Localizes one selected row on an arbitrary supplied scalar-chart Jordan profile.</summary>
    /// <param name="characterId">Native ordinary character ID.</param><param name="label">Supplied profile in this vector dimension.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public GOOddCharacterExpression Expression(string characterId, GOOddJordanClass label, int maximumTerms = 100_000) =>
        new(Character(characterId), label, QMod4, maximumTerms);
    /// <summary>Prepares a complete ordinary value for native row and class identities.</summary>
    /// <param name="characterId">Native character ID.</param><param name="classId">Native marked class ID.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    public GOOddSelectedExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId); var col = Class(classId);
        return previous.Get((row.Id, col.Id, maximumTerms), () => new(row, col, QMod4, maximumTerms));
    }
    /// <summary>Pages native ordered terms with the selected identities and field branch.</summary>
    /// <param name="characterId">Native row ID.</param><param name="classId">Native class ID.</param>
    /// <param name="offset">Nonnegative term offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size.</param><param name="maximumTerms">Complete-expansion budget, independent of the window.</param>
    public GOOddExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32, int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit); var full = Expression(characterId, classId, maximumTerms);
        return new(full.Character, full.Class, QMod4, window.Read(full.Terms));
    }
    /// <summary>Copies and validates one marked pair without expanding its value.</summary>
    /// <param name="characterId">Native SO/scalar row ID.</param><param name="classId">Native class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly Class.Inputs, with actual c rather than c².</param>
    /// <param name="exponents">Free SO starts followed by the scalar exponent.</param>
    public GOOddRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Character(characterId), Class(classId), QMod4, fieldSize, eigenvalues, exponents);
    /// <summary>Checks both marked domains and evaluates every selected ordinary term.</summary>
    /// <param name="characterId">Native row ID.</param><param name="classId">Native class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">SO class turns followed by c in Class.Inputs names.</param>
    /// <param name="exponents">Ordered SO and scalar exponents.</param><param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(string characterId, string classId,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);
    /// <summary>Replays a validated point in this or an identically scoped reopened selector.</summary>
    /// <param name="point">Immutable scalar/SO marked pair.</param><param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(GOOddRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).Native.SpecializeValidated(point.Point);
    }
}
