using System.Numerics;

namespace Chevie;

public sealed partial class POImageCharacterSelector
{
    private readonly LastExpression<(string Row, string Column), POImageExpression> previous = new();

    /// <summary>Prepares the exact O expression on the canonical lift with the quotient constraints attached.</summary>
    /// <param name="characterId">Native PO-image character ID.</param><param name="classId">Native PO-image class ID.</param>
    public POImageExpression Expression(string characterId, string classId)
    {
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id), () => new(cover, row, column, maximumTerms));
    }

    /// <summary>Reads the ordered terms with the complete expression budget fixed by the selector.</summary>
    /// <param name="characterId">Native PO-image character ID.</param><param name="classId">Native PO-image class ID.</param>
    /// <param name="offset">Zero-based offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public POImageExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32)
    {
        var window = new PageWindow(offset, limit);
        var e = Expression(characterId, classId);
        return new(e.Character, e.Class, QMod4, window.Read(e.Terms));
    }

    /// <summary>Validates and copies both sets of marks without expanding a character value.</summary>
    /// <param name="characterId">Native PO-image character ID.</param><param name="classId">Native PO-image class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Rational turns under the names of the canonical isometry lift.</param>
    /// <param name="exponents">Free dual exponents in input order.</param>
    public POImageRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(cover, Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);

    /// <summary>Evaluates a marked value in the finite image, checking the scalar order even at a zero trace.</summary>
    /// <param name="characterId">Native PO-image character ID.</param><param name="classId">Native PO-image class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named turns of the canonical O lift.</param>
    /// <param name="exponents">Free dual exponents in input order.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) =>
        Expression(characterId, classId).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays a validated pair in the same dimension, Witt form and field residue.</summary>
    /// <param name="point">Snapshot returned by Representative.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        POImageRepresentative point)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id).Native.Replay(point.Lift);
    }

    /// <summary>Descends either marked O lift after checking the character on −I.</summary>
    /// <param name="lift">An O point in the same dimension, form and residue. Negation exchanges the
    /// two fixed spaces with their discriminants and adds half a turn to each free root.</param>
    /// <exception cref="ArgumentException">The scope differs or −I acts nontrivially.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeLift(
        OEvenRepresentative lift)
    {
        ArgumentNullException.ThrowIfNull(lift);
        ProjectiveOrthogonalDescent.RequireTrivialOnNegation(lift.Character.Orthogonal, lift.FieldSize, lift.Exponents);
        return cover.Specialize(lift, maximumTerms);
    }
}
