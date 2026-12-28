using System.Numerics;

namespace Chevie;

public sealed partial class GSpCharacterCatalog
{
    internal IEnumerable<GSpCharacterFamily> Families => rows.Replay();
    internal IEnumerable<GSpClassFamily> ClassFamilies => columns.Replay();
    private readonly FamilyStream<GSpClassFamily> columns;
    private readonly string columnPrefix;
    private readonly LastExpression<(string Row, string Column, int Budget), GSpSelectedExpression> previous = new();

    private IEnumerable<GSpClassFamily> EnumerateClasses()
    {
        var index = 0;
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
        foreach (var label in ClassCatalog(branch).ClassTypes)
            yield return new(identity, index++, label);
    }

    /// <summary>Pages compressed classes in native order, square multipliers before nonsquare.</summary>
    /// <param name="offset">Zero-based family index or the preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    /// <remarks>Only the requested prefix and one lookahead family are constructed.
    /// Small-field zero-multiplicity families retain their IDs and positions.</remarks>
    public OrdinaryPage<GSpClassFamily> Classes(int offset = 0, int limit = 32) =>
        columns.Page(offset, limit, static c => c);

    /// <summary>Replays an exact class ID in this GSp rank and field residue branch.</summary>
    /// <param name="id">A class identifier from Classes in this scope.</param>
    /// <exception cref="ArgumentException">The ID has a different side, branch, index or label.</exception>
    public GSpClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);

    /// <summary>Counts all rational GSp classes, summing over both multiplier branches.</summary>
    /// <param name="fieldSize">An arbitrary-precision odd prime power satisfying QMod4.</param>
    /// <remarks>This visits the compressed class catalog and does not construct value tables.</remarks>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return columns.Replay().Aggregate(BigInteger.Zero, (sum, c) => sum +
            FamilyCount.Evaluate(fieldSize, c.Multiplicity, c.Capacities.Select(p => (p.Required, p.Available))));
    }

    /// <summary>Prepares the complete ordinary value for replayable character and class IDs.</summary>
    /// <param name="characterId">Native character identifier in this residue branch.</param>
    /// <param name="classId">Native class identifier, including its multiplier branch and rational labels.</param>
    /// <param name="maximumTerms">Positive bound on the complete expansion, independent of page size.</param>
    /// <returns>The last prepared pair is reused when both IDs and the budget agree.</returns>
    /// <exception cref="ArgumentException">An identifier belongs to another scope or side.</exception>
    /// <exception cref="InvalidOperationException">The complete expression exceeds maximumTerms.</exception>
    public GSpSelectedExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(this, row, column, maximumTerms));
    }

    /// <summary>Reads an ordered term window while retaining the selected families and field conditions.</summary>
    /// <param name="characterId">Native character identifier.</param>
    /// <param name="classId">Native class identifier.</param>
    /// <param name="offset">Zero-based term offset or the preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    /// <param name="maximumTerms">Budget for the complete expression, including terms outside this page.</param>
    public GSpExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var expression = Expression(characterId, classId, maximumTerms);
        return new(expression.Character, expression.Class, QMod4, window.Read(expression.Terms));
    }

    /// <summary>Copies and validates marked class and character inputs without expanding a value.</summary>
    /// <param name="characterId">Native character identifier, including its Clifford stabilizer.</param>
    /// <param name="classId">Native class identifier and its coupled rational labels.</param>
    /// <param name="fieldSize">Odd prime power on this branch, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the case-sensitive names in the class Inputs, as rational turns.</param>
    /// <param name="exponents">Unreduced integers in Character.Inputs order, with omega last.</param>
    /// <returns>An immutable snapshot preserving the supplied marks and their generator relations.</returns>
    public GSpRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(this, Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);

    /// <summary>Validates both marked domains and specializes the complete selected ordinary expression.</summary>
    /// <param name="characterId">Native character identifier.</param>
    /// <param name="classId">Native class identifier.</param>
    /// <param name="fieldSize">Odd prime power on QMod4 with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, with supplied rational turns.</param>
    /// <param name="exponents">Free determinant digits followed by omega, with coupled relations retained.</param>
    /// <param name="maximumTerms">Positive complete-expansion budget.</param>
    /// <returns>Positive degree, exact cyclotomic value and all ordered contributions.</returns>
    /// <exception cref="OverflowException">A reduced phase conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays an immutable point in this catalog or an identical reopened catalog.</summary>
    /// <param name="point">Validated marked character/class pair and field.</param>
    /// <param name="maximumTerms">Positive budget for the complete expression, independent of prior pages.</param>
    /// <returns>The full exact value, preserving the point's multiplier and determinant marks.</returns>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        GSpRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        var expression = Expression(point.Character.Id, point.Class.Id, maximumTerms);
        return expression.Native.SpecializeValidated(point.Marked);
    }
}
