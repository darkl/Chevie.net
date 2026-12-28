using System.Numerics;

namespace Chevie;

public sealed partial class PSpCharacterSelector
{
    private readonly LastExpression<(string Row, string Column, int Budget), PSpCharacterExpression> previous = new();

    /// <summary>Prepares the complete individual ordinary expression on one canonical scalar quotient class.</summary>
    /// <param name="characterId">Native center-trivial ordered character ID.</param>
    /// <param name="classId">Native decorated class and scalar-stratum ID.</param>
    /// <param name="maximumTerms">Positive budget for the complete Sp Fourier and cycle expansion.</param>
    /// <exception cref="InvalidOperationException">The complete expansion exceeds maximumTerms.</exception>
    public PSpCharacterExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId);
        var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(row, column, QMod4, maximumTerms));
    }

    /// <summary>Reads an ordered exact term window without losing the marked identities or Gauss branch.</summary>
    /// <param name="characterId">Native ordered character ID.</param>
    /// <param name="classId">Native scalar quotient class ID.</param>
    /// <param name="offset">Nonnegative term offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    /// <param name="maximumTerms">Budget for the complete expression, including terms outside this window.</param>
    public PSpExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var expression = Expression(characterId, classId, maximumTerms);
        return new(expression.Character, expression.Class, QMod4, window.Read(expression.Terms));
    }

    /// <summary>Copies and validates an exact marked lift without constructing a character expansion.</summary>
    /// <param name="characterId">Native individual center-trivial character ID.</param>
    /// <param name="classId">Native canonical class and scalar stratum.</param>
    /// <param name="fieldSize">Odd prime power on QMod4, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, with rational turns.</param>
    /// <param name="exponents">Unreduced free starts in Character.Inputs order.</param>
    public PSpRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(Character(characterId), Class(classId), QMod4, fieldSize, eigenvalues, exponents);

    /// <summary>Validates and evaluates every term at a supplied marked quotient lift.</summary>
    /// <param name="characterId">Native center-trivial individual character ID.</param>
    /// <param name="classId">Native projective class and decorated scalar stratum.</param>
    /// <param name="fieldSize">Odd prime power on QMod4; characteristic is at most 2^53−1 and extension sizes are arbitrary precision.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, with rational turns modulo one.</param>
    /// <param name="exponents">Unreduced free determinant starts with the selected parities.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    /// <returns>The positive individual degree and exact cyclotomic radical value.</returns>
    public (BigInteger Degree, CyclotomicRadicalValue Value) Specialize(string characterId, string classId,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents,
        int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays an immutable point in this or an identically scoped reopened selector.</summary>
    /// <param name="point">Validated class lift, ordered character marks and scalar stratum.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    public (BigInteger Degree, CyclotomicRadicalValue Value) Specialize(PSpRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Expression(point.Character.Id, point.Class.Id, maximumTerms).SpecializeValidated(point);
    }
}
