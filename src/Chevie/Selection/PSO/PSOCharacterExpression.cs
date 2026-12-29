using System.Numerics;

namespace Chevie;

/// <summary>A selected PSO ordinary value on the canonical marked GSO lift.</summary>
public sealed class PSOCharacterExpression
{
    private readonly GSOCharacterCatalog cover;
    /// <summary>Center-trivial family with the proper embedding and connected choice retained.</summary>
    public PSOCharacterFamily Character { get; }
    /// <summary>Rational adjoint family with its marked lift.</summary>
    public PSOClassFamily Class { get; }
    /// <summary>Required odd residue modulo four.</summary>
    public int QMod4 => cover.QMod4;
    /// <summary>Underlying GSO expression before substituting the dependent multiplier.</summary>
    public GSOCharacterExpression Native { get; }
    /// <summary>Positive generic degree of the selected irreducible.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete ordered terms in the scalar quotient chart shared with PGO.</summary>
    /// <remarks>The terms come from the selected GSO lift. Its two proper embeddings remain distinct.</remarks>
    public IReadOnlyList<PGOCharacterTerm> Terms { get; }

    internal PSOCharacterExpression(GSOCharacterCatalog cover, PSOCharacterFamily row, PSOClassFamily column, int budget)
    {
        (this.cover, Character, Class) = (cover, row, column);
        Native = new(cover, row.Lift, column.Class.Lift, budget);
        Terms = Array.AsReadOnly(Native.Terms.Select(t =>
            new PGOCharacterTerm(t.Coefficient, t.Arguments, t.Powers, row.Descent)).ToArray());
    }

    /// <summary>Checks the lift and all unreduced determinant marks, then evaluates the complete exact trace.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Case-sensitive rational turns on the GSO lift, including mu and c.</param>
    /// <param name="exponents">Original free determinant starts in character input order.</param>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        var point = new PSORepresentative(cover, Character, Class, fieldSize, eigenvalues, exponents);
        return Native.SpecializeValidated(point.Lift.Marked);
    }
}

/// <summary>One page of a complete PSO value with the original pair of native IDs.</summary>
/// <param name="Character">Selected character.</param><param name="Class">Selected projective class.</param>
/// <param name="QMod4">Odd field residue.</param><param name="Terms">Ordered term window.</param>
public sealed record PSOExpressionPage(PSOCharacterFamily Character, PSOClassFamily Class,
    int QMod4, OrdinaryPage<PGOCharacterTerm> Terms)
{
    /// <summary>Degree of the irreducible, independent of the window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}
