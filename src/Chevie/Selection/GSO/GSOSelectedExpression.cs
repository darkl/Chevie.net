using System.Numerics;

namespace Chevie;

/// <summary>A complete selected GSO ordinary expression on one odd-field residue.</summary>
public sealed class GSOSelectedExpression
{
    /// <summary>Selected native character family and Clifford lift.</summary>
    public GSOCharacterFamily Character { get; }
    /// <summary>Selected native class family and intrinsic rational orientation.</summary>
    public GSOClassFamily Class { get; }
    /// <summary>Required residue one or three modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Supplied-class engine used by this same selected pair.</summary>
    public GSOCharacterExpression Native { get; }
    /// <summary>Positive generic degree, independent of a term window.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete ordered exact terms.</summary>
    public IReadOnlyList<GSOCharacterTerm> Terms => Native.Terms;
    internal GSOSelectedExpression(GSOCharacterCatalog catalog, GSOCharacterFamily row, GSOClassFamily column, int budget)
    {
        (Character, Class, QMod4) = (row, column, catalog.QMod4);
        Native = new(catalog, row, column.Class, budget);
    }

    /// <summary>Validates both original marked domains and evaluates every term.</summary>
    /// <param name="fieldSize">Compatible odd prime power, characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named class turns, including mu and c.</param>
    /// <param name="exponents">Original determinant and omega starts.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        Native.Specialize(fieldSize, eigenvalues, exponents);
}

/// <summary>An ordered GSO term window retaining native family identities and the field branch.</summary>
/// <param name="Character">Character family.</param><param name="Class">Class family.</param>
/// <param name="QMod4">Odd residue.</param><param name="Terms">Requested term window.</param>
public sealed record GSOExpressionPage(GSOCharacterFamily Character, GSOClassFamily Class, int QMod4,
    OrdinaryPage<GSOCharacterTerm> Terms)
{
    /// <summary>Degree of the selected character, independent of the page.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}
