using System.Numerics;

namespace Chevie;

/// <summary>An immutable marked O±(2n,q) character and class pair for exact replay.</summary>
public sealed class OEvenRepresentative
{
    /// <summary>The original character family with its Clifford choice.</summary>
    public OEvenCharacterFamily Character { get; }
    /// <summary>The original class family with its connected frames or two discriminant signs.</summary>
    public OEvenClassFamily Class { get; }
    /// <summary>Validated field size on the selected odd residue.</summary>
    public BigInteger FieldSize => Marks.FieldSize;
    /// <summary>Supplied rational turns copied under the canonical class names.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Marks.Eigenvalues;
    /// <summary>Original integer exponents in dual orbit order.</summary>
    public IReadOnlyList<BigInteger> Exponents => Marks.Exponents;
    internal IsometryMarkedPoint Marks { get; }

    internal OEvenRepresentative(OEvenCharacterFamily row, OEvenClassFamily column, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        (Character, Class) = (row, column);
        Marks = IsometryMarkedPoint.Create(row, column.Class, fieldSize, eigenvalues, exponents);
    }
}
