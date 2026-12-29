using System.Numerics;

namespace Chevie;

public sealed partial class OEvenCharacterCatalog
{
    private readonly LastExpression<(string Row, string Column, int Budget), OEvenSelectedExpression> previous = new();

    /// <summary>Localizes an ordinary irreducible on a supplied full isometry class.</summary>
    /// <param name="characterId">Native O character ID with its Clifford choice.</param>
    /// <param name="label">A proper or reversing class of this dimension, form and residue.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion and localization.</param>
    public OEvenCharacterExpression Expression(string characterId, OEvenJordanClass label, int maximumTerms = 100_000) =>
        new(this, Character(characterId), label, maximumTerms);

    /// <summary>Prepares the complete ordinary value for two replayable O family IDs.</summary>
    /// <param name="characterId">Native O character ID with its Clifford choice.</param>
    /// <param name="classId">Native O class ID with its component and rational marks.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion and localization.</param>
    /// <exception cref="InvalidOperationException">An expansion or the combined restriction exceeds the budget.</exception>
    public OEvenSelectedExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(this, row, column, maximumTerms));
    }

    /// <summary>Reads a term page in native order, preserving the field branch even for a zero trace.</summary>
    /// <param name="characterId">Native O character ID.</param>
    /// <param name="classId">Native O class ID.</param>
    /// <param name="offset">Zero-based offset or the preceding page's NextOffset.</param>
    /// <param name="limit">Positive number of terms to return.</param>
    /// <param name="maximumTerms">Budget for the complete expression, independent of page size.</param>
    public OEvenExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var expression = Expression(characterId, classId, maximumTerms);
        return new(expression.Character, expression.Class, QMod4, window.Read(expression.Terms));
    }

    /// <summary>Validates and copies both marked inputs without expanding the character sum.</summary>
    /// <param name="characterId">Native O character ID.</param>
    /// <param name="classId">Native O class ID.</param>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational turns of the free reciprocal roots.</param>
    /// <param name="exponents">One integer per free dual orbit in input order.</param>
    public OEvenRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Representative(characterId, fieldSize, exponents), Class(classId), eigenvalues);

    /// <summary>Evaluates a selected ordinary character and every contribution in symbolic order.</summary>
    /// <param name="characterId">Native O character ID.</param>
    /// <param name="classId">Native O class ID.</param>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational turns of the free reciprocal roots.</param>
    /// <param name="exponents">One integer per free dual orbit in input order.</param>
    /// <param name="maximumTerms">Positive budget for the complete expression.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays both marks in a catalog with the same dimension, Witt form and odd residue.</summary>
    /// <param name="point">Immutable marked pair returned by this or an equivalent catalog.</param>
    /// <param name="maximumTerms">Positive budget for the complete expression.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        OEvenRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).Native
            .SpecializeValidated(point.FieldSize, point.Phases, point.Exponents);
    }
}
