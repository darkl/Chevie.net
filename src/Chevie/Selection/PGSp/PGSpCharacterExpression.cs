using System.Numerics;

namespace Chevie;

/// <summary>One selected PGSp ordinary expression with the complete ordered center-descended terms.</summary>
public sealed class PGSpCharacterExpression
{
    private readonly GSpCharacterCatalog cover;
    /// <summary>Native center-trivial character family and multiplier solution.</summary>
    public PGSpCharacterFamily Character { get; }
    /// <summary>Canonical projective class family and exact scalar stratum.</summary>
    public PGSpClassFamily Class { get; }
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 => cover.QMod4;
    /// <summary>Existing GSp expression on the declared lift, before eliminating omega.</summary>
    public GSpCharacterExpression Native { get; }
    /// <summary>Positive generic degree in q.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Full native term order, with an explicit dependent multiplier on every term.</summary>
    public IReadOnlyList<PGSpCharacterTerm> Terms { get; }

    internal PGSpCharacterExpression(GSpCharacterCatalog cover, PGSpCharacterFamily row, PGSpClassFamily column, int budget)
    {
        (this.cover, Character, Class) = (cover, row, column);
        Native = new(cover, row.Lift, column.Lift, budget);
        Terms = Array.AsReadOnly(Native.Terms.Select(t => new PGSpCharacterTerm(t, row)).ToArray());
    }

    /// <summary>Validates the marked scalar stratum and evaluates the existing exact GSp expression with dependent omega.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the native class Inputs names, with rational turns.</param>
    /// <param name="exponents">Unreduced free determinant starts in Character.Inputs order.</param>
    /// <returns>The positive degree, exact value and complete ordered contributions.</returns>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        var point = new PGSpRepresentative(cover, Character, Class, fieldSize, eigenvalues, exponents);
        return Native.Specialize(fieldSize, point.Eigenvalues, [.. point.Exponents, point.MultiplierExponent]);
    }
}

/// <summary>One ordered PGSp term window with the complete selected identities and field branch.</summary>
/// <param name="Character">Native center-trivial character branch.</param>
/// <param name="Class">Native projective class and scalar stratum.</param>
/// <param name="QMod4">Required field residue modulo four.</param>
/// <param name="Terms">Requested ordered term window.</param>
public sealed record PGSpExpressionPage(PGSpCharacterFamily Character, PGSpClassFamily Class,
    int QMod4, OrdinaryPage<PGSpCharacterTerm> Terms)
{
    /// <summary>Generic degree independent of the requested term window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}
