using System.Numerics;

namespace Chevie;

public sealed partial class OOddCharacterSelector
{
    private readonly LastExpression<(string Row, string Column, int Budget), OOddCharacterExpression> previous = new();

    /// <summary>Localizes the SO expression and attaches the fixed scalar power on the selected component.</summary>
    /// <param name="characterId">Character ID in this selector.</param><param name="classId">Class ID in this selector.</param>
    /// <param name="maximumTerms">Positive budget for the complete SO expansion.</param>
    public OOddCharacterExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () =>
        {
            var source = so.OddExpression.Get((row.Orthogonal.Id, column.Orthogonal.Id, maximumTerms),
                () => row.Source.Expression(column.OrthogonalClass, maximumTerms));
            return new(row, column, QMod4, source);
        });
    }

    /// <summary>Pages the complete ordered sum with its original class and character identities.</summary>
    /// <param name="characterId">Character ID in this selector.</param><param name="classId">Class ID in this selector.</param>
    /// <param name="offset">Zero-based term offset.</param><param name="limit">Positive page size.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget, independent of the page size.</param>
    public OOddExpressionPage ExpressionPage(string characterId, string classId,
        int offset = 0, int limit = 32, int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var expression = Expression(characterId, classId, maximumTerms);
        return new(expression.Character, expression.Class, QMod4, window.Read(expression.Terms));
    }

    /// <summary>Copies and validates one marked pair without expanding the character.</summary>
    /// <param name="characterId">Character ID in this selector.</param><param name="classId">Class ID in this selector.</param>
    /// <param name="fieldSize">Compatible odd prime power of characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Named eigenvalue turns of the normalized SO class.</param>
    /// <param name="exponents">Free SO character exponents in input order.</param>
    public OOddRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Character(characterId), Class(classId), QMod4, fieldSize, eigenvalues, exponents);

    /// <summary>Checks all supplied marks and evaluates the degree, value and ordered contributions exactly.</summary>
    /// <param name="characterId">Character ID in this selector.</param><param name="classId">Class ID in this selector.</param>
    /// <param name="fieldSize">Compatible odd prime power of characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Named eigenvalue turns of the normalized SO class.</param>
    /// <param name="exponents">Free SO character exponents in input order.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays a validated point in an identically scoped selector.</summary>
    /// <param name="point">Immutable marks from the same target, dimension and residue.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        OOddRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).SpecializeValidated(point);
    }

    /// <summary>Evaluates a center-trivial O character on either lift of a finite projective class.</summary>
    /// <remarks>Both images have the unique determinant-one representative h = det(g) g.</remarks>
    /// <param name="lift">A full O point with central sign +1 and either determinant sign.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    /// <exception cref="ArgumentException">The target is full O, the lift fails descent, or its rank or residue differs.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeLift(
        OOddRepresentative lift, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(lift);
        if (Full || lift.Character.CentralSign != 1)
            throw new ArgumentException("Finite projective descent requires a full O lift with central sign +1.", nameof(lift));
        SelectorFields.OddResidue(lift.FieldSize, QMod4);
        var source = so.Expression(lift.Character.Orthogonal.Id, lift.Class.Orthogonal.Id, maximumTerms);
        return source.SpecializeValidated(lift.FieldSize, lift.Marks.Phases, lift.Exponents);
    }
}
