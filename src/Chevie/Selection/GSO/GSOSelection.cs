using System.Numerics;

namespace Chevie;

public sealed partial class GSOCharacterCatalog
{
    private readonly LastExpression<(string Row, string Column, int Budget), GSOSelectedExpression> previous = new();

    /// <summary>Localizes a selected ordinary family on a supplied marked GSO class.</summary>
    /// <param name="characterId">Native character ID.</param><param name="label">Class in this dimension, form and residue.</param>
    /// <param name="maximumTerms">Positive complete Fourier/matching/term budget.</param>
    public GSOCharacterExpression Expression(string characterId, GSOJordanClass label, int maximumTerms = 100_000) =>
        new(this, Character(characterId), label, maximumTerms);

    /// <summary>Prepares the complete selected ordinary expression with immutable native family identities.</summary>
    /// <param name="characterId">Native character ID.</param><param name="classId">Native class ID.</param>
    /// <param name="maximumTerms">Positive budget for the complete expression, independently of page size.</param>
    public GSOSelectedExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(this, row, column, maximumTerms));
    }

    /// <summary>Reads ordered exact terms while retaining both families and their field branch.</summary>
    /// <param name="characterId">Native character ID.</param><param name="classId">Native class ID.</param>
    /// <param name="offset">Nonnegative term offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    /// <param name="maximumTerms">Budget for all terms, including those outside the requested page.</param>
    public GSOExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var expression = Expression(characterId, classId, maximumTerms);
        return new(expression.Character, expression.Class, QMod4, window.Read(expression.Terms));
    }

    /// <summary>Copies and validates a complete marked GSO character/class pair without expanding a sum.</summary>
    /// <param name="characterId">Native character ID with its connected lift.</param><param name="classId">Native class ID and orientation.</param>
    /// <param name="fieldSize">Compatible odd prime power, characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Original rational class turns under the exact Class.Inputs names.</param>
    /// <param name="exponents">Original determinant starts and omega in Character.Inputs order.</param>
    public GSORepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(this, Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);

    /// <summary>Checks both domains and evaluates the full exact selected ordinary value.</summary>
    /// <param name="characterId">Native character ID.</param><param name="classId">Native class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power, characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational class turns, retaining the root and multiplier.</param>
    /// <param name="exponents">Unreduced determinant and omega marks.</param><param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays an immutable marked pair in the same or an identical reopened catalog.</summary>
    /// <param name="point">Validated selected pair, preserving its original lifts and starts.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        GSORepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).Native.SpecializeValidated(point.Marked);
    }
}
