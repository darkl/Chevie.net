using System.Numerics;

namespace Chevie;

/// <summary>An immutable GO character/class pair with original multiplier, root, orientation and dual starts.</summary>
public sealed class GORepresentative
{
    internal OrthogonalMarkedPoint Marked { get; }
    /// <summary>Native character family, including its Clifford extension.</summary>
    public GOCharacterFamily Character { get; }
    /// <summary>Native class family, including its rational marks.</summary>
    public GOClassFamily Class { get; }
    /// <summary>Validated odd prime-power field size.</summary>
    public BigInteger FieldSize => Marked.FieldSize;
    /// <summary>Copied case-sensitive original class turns.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Marked.Values;
    /// <summary>Copied unreduced determinant starts followed by omega.</summary>
    public IReadOnlyList<BigInteger> Exponents => Marked.Digits;
    internal GORepresentative(GOCharacterCatalog catalog, GOCharacterFamily row, GOClassFamily column,
        BigInteger q, IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits)
    {
        (Character, Class) = (row, column);
        Marked = OrthogonalMarkedPoint.Create(catalog, row, column.Class, q, values, digits);
    }
}
