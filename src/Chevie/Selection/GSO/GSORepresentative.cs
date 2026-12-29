using System.Numerics;

namespace Chevie;

/// <summary>An immutable GSO character/class pair with original multiplier, root, orientation and dual starts.</summary>
public sealed class GSORepresentative
{
    internal OrthogonalMarkedPoint Marked { get; }
    /// <summary>Native character family, including its Clifford extension.</summary>
    public GSOCharacterFamily Character { get; }
    /// <summary>Native class family, including its proper rational marks.</summary>
    public GSOClassFamily Class { get; }
    /// <summary>Validated odd prime-power field size.</summary>
    public BigInteger FieldSize => Marked.FieldSize;
    /// <summary>Copied case-sensitive original class turns.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Marked.Values;
    /// <summary>Copied unreduced determinant starts followed by omega.</summary>
    public IReadOnlyList<BigInteger> Exponents => Marked.Digits;
    internal GSORepresentative(GSOCharacterCatalog catalog, GSOCharacterFamily row, GSOClassFamily column,
        BigInteger q, IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits)
    {
        (Character, Class) = (row, column);
        Marked = OrthogonalMarkedPoint.Create(catalog, row, column.Class, q, values, digits);
    }
}
