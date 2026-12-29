using System.Numerics;

namespace Chevie;

public sealed partial class PSOImageCharacterSelector
{
    private readonly LastExpression<(string Row, string Column), PSOImageExpression> previous = new();

    /// <summary>Descends a selected SO expression with all spinor, determinant and nonuniform terms.</summary>
    /// <param name="characterId">Finite-image character ID.</param><param name="classId">Finite-image class ID.</param>
    public PSOImageExpression Expression(string characterId, string classId)
    {
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id), () => new(row, column, cover.Expression(row.Lift.Id, column.Lift.Id)));
    }

    /// <summary>Reads a term window in the complete selected expression with its field branch resolved.</summary>
    /// <param name="characterId">Finite-image character ID.</param><param name="classId">Finite-image class ID.</param>
    /// <param name="offset">Zero-based offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public PSOImageExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32)
    {
        var window = new PageWindow(offset, limit);
        var e = Expression(characterId, classId);
        return new(e.Character, e.Class, QMod4, window.Read(e.Terms));
    }

    /// <summary>Validates and copies both sets of marks without expanding an ordinary value.</summary>
    /// <param name="characterId">Finite-image character ID.</param><param name="classId">Finite-image class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational turns of the SO lift in the selected frame.</param>
    /// <param name="exponents">Free SO exponents in character input order.</param>
    public PSOImageRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Character(characterId), Class(classId), QMod4, fieldSize, eigenvalues, exponents);

    /// <summary>Evaluates an exact finite-image trace on a marked SO lift.</summary>
    /// <param name="characterId">Finite-image character ID.</param><param name="classId">Finite-image class ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Rational turns for exactly the class inputs x1, x2, …</param>
    /// <param name="exponents">Free SO exponents in character input order.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) =>
        Expression(characterId, classId).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays a validated pair in an identically scoped finite-image selector.</summary>
    /// <param name="point">A snapshot returned by Representative.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        PSOImageRepresentative point)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id).Native.Specialize(point.Lift);
    }

    /// <summary>Descends either SO lift, checking the action of −I even when the trace vanishes.</summary>
    /// <param name="lift">A validated SOEven point with its original roots, connected labels and proper frame.</param>
    /// <exception cref="ArgumentException">The SO scope differs or the character acts nontrivially on −I.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeLift(
        SOEvenRepresentative lift)
    {
        ArgumentNullException.ThrowIfNull(lift);
        ProjectiveOrthogonalDescent.RequireTrivialOnNegation(lift.Character, lift.FieldSize, lift.Exponents);
        return cover.Specialize(lift);
    }
}
