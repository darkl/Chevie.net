using System.Numerics;

namespace Chevie;

/// <summary>A selected ordinary O±(2n,q) value with its native character and class IDs.</summary>
public sealed class OEvenSelectedExpression
{
    /// <summary>Selected character with its ordered SO restriction.</summary>
    public OEvenCharacterFamily Character => Native.Character;
    /// <summary>Selected class family including all rational marks.</summary>
    public OEvenClassFamily Class { get; }
    /// <summary>Required residue of q modulo four.</summary>
    public int QMod4 => Native.QMod4;
    /// <summary>Expression on the underlying marked isometry class.</summary>
    public OEvenCharacterExpression Native { get; }
    /// <summary>Generic degree, independent of the class and term window.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete ordered terms on the selected residue branch.</summary>
    public IReadOnlyList<SOEvenCharacterTerm> Terms => Native.Terms;

    internal OEvenSelectedExpression(OEvenCharacterCatalog catalog, OEvenCharacterFamily row, OEvenClassFamily column, int budget)
    {
        Class = column;
        Native = new(catalog, row, column.Class, budget);
    }

    /// <summary>Validates the field and both marked domains and evaluates all terms exactly.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational turns of the free reciprocal roots.</param>
    /// <param name="exponents">Integer dual exponents in character input order.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        Native.Specialize(fieldSize, eigenvalues, exponents);

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Replay(
        OEvenRepresentative point)
    {
        if (point.Character.Id != Character.Id || point.Class.Id != Class.Id)
            throw new ArgumentException("The marked O point belongs to a different selected pair.", nameof(point));
        return point.Marks.EvaluateEven(Degree, Terms);
    }
}

/// <summary>An ordered term window retaining both family IDs and the field branch.</summary>
/// <param name="Character">Selected character with its Clifford choice.</param>
/// <param name="Class">Selected class with its determinant component and rational marks.</param>
/// <param name="QMod4">Required odd residue of q.</param>
/// <param name="Terms">Requested terms with the quadratic sign of −1 resolved.</param>
public sealed record OEvenExpressionPage(OEvenCharacterFamily Character, OEvenClassFamily Class,
    int QMod4, OrdinaryPage<SOEvenCharacterTerm> Terms)
{
    /// <summary>Generic degree of the selected irreducible.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}
