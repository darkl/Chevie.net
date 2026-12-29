using System.Numerics;

namespace Chevie;

/// <summary>A selected even-SO ordinary expression with its residue branch resolved.</summary>
public sealed class SOEvenSelectedExpression
{
    /// <summary>Character family, including the replayable common-selector ID and component marks.</summary>
    public SOEvenCharacterFamily Character { get; }
    /// <summary>Class family, including its ID, connected representatives and orientation.</summary>
    public SOEvenClassFamily Class { get; }
    /// <summary>Required residue 1 or 3 of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Supplied-class expression before fixing the sign of −1.</summary>
    public SOEvenCharacterExpression Native { get; }
    /// <summary>Positive generic degree in q.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Full ordered terms with the branch's quadratic sign of −1 applied.</summary>
    public IReadOnlyList<SOEvenCharacterTerm> Terms { get; }

    internal SOEvenSelectedExpression(SOEvenCharacterFamily row, SOEvenClassFamily column, int residue, int limit)
    {
        (Character, Class, QMod4) = (row, column, residue);
        Native = new(column.Class, row, limit);
        Terms = Array.AsReadOnly(Native.Terms.Select(t => t.AtResidue(residue)).ToArray());
    }

    /// <summary>Checks the field branch and both marked domains, then evaluates the entire expression exactly.</summary>
    /// <param name="fieldSize">Odd prime power on QMod4 with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Exactly the named class inputs with rational turns modulo one.</param>
    /// <param name="exponents">Integer dual exponents in Character.Factors order.</param>
    /// <returns>The degree, exact value and contributions in the full symbolic order.</returns>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        SOEvenCharacterSelector.CheckField(fieldSize, QMod4);
        return Native.Specialize(fieldSize, eigenvalues, exponents);
    }

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        SOEvenRepresentative point)
    {
        if (point.Character.Id != Character.Id || point.Class.Id != Class.Id)
            throw new ArgumentException("The marked SO point belongs to a different selected pair.", nameof(point));
        return Native.SpecializeValidated(point.FieldSize, point.Phases, point.Exponents);
    }
}

/// <summary>One ordered term window with the full selected families and field branch.</summary>
/// <param name="Character">Selected dual family, including its component and embedding marks.</param>
/// <param name="Class">Selected class, including all equivalent connected representatives.</param>
/// <param name="QMod4">Required residue of the odd field size.</param>
/// <param name="Terms">Requested term window with the quadratic sign of −1 resolved.</param>
public sealed record SOEvenExpressionPage(SOEvenCharacterFamily Character, SOEvenClassFamily Class,
    int QMod4, OrdinaryPage<SOEvenCharacterTerm> Terms)
{
    /// <summary>Degree of the selected character, independent of the term window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}
