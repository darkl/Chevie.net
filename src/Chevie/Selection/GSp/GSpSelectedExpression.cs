using System.Numerics;

namespace Chevie;

/// <summary>One common-selector GSp ordinary expression on a fixed odd residue branch.</summary>
/// <remarks>The class family retains the multiplier square class, rational-label orbit and
/// native input order. All coefficients and argument trees come from the supplied-class engine.</remarks>
public sealed class GSpSelectedExpression
{
    /// <summary>Selected native character family and Clifford stabilizer.</summary>
    public GSpCharacterFamily Character { get; }
    /// <summary>Selected native class family with its replay ID and coupled rational marks.</summary>
    public GSpClassFamily Class { get; }
    /// <summary>Required residue one or three of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Complete supplied-class expression, retaining its existing variable ordering.</summary>
    public GSpCharacterExpression Native { get; }
    /// <summary>Positive generic degree in q, independent of any term window.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete ordered exact terms, including all fixed multiplier and scalar powers.</summary>
    public IReadOnlyList<GSpCharacterTerm> Terms => Native.Terms;

    internal GSpSelectedExpression(GSpCharacterCatalog catalog, GSpCharacterFamily row, GSpClassFamily column, int budget)
    {
        (Character, Class, QMod4) = (row, column, catalog.QMod4);
        Native = new(catalog, row, column.Class, budget);
    }

    /// <summary>Checks both marked domains and evaluates every term, including those outside prior pages.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, with rational turns modulo one.</param>
    /// <param name="exponents">Integers in Character.Inputs order, including omega last.</param>
    /// <returns>The positive degree, exact cyclotomic value and contributions in full native order.</returns>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        Native.Specialize(fieldSize, eigenvalues, exponents);
}

/// <summary>An ordered GSp term window with complete family identities and branch conditions.</summary>
/// <param name="Character">Character family, with its free-generator relations and Clifford stabilizer.</param>
/// <param name="Class">Class family, with its multiplier branch and rational-label orbit.</param>
/// <param name="QMod4">Required residue of the odd prime-power field.</param>
/// <param name="Terms">The requested ordered term window.</param>
public sealed record GSpExpressionPage(GSpCharacterFamily Character, GSpClassFamily Class,
    int QMod4, OrdinaryPage<GSpCharacterTerm> Terms)
{
    /// <summary>Degree of the selected character, independent of the term window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}
