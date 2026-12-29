using System.Numerics;

namespace Chevie;

/// <summary>Immutable marks for an ordinary pair in O(2n+1,q) or one of its finite images.</summary>
/// <remarks>The eigenvalues and exponents belong to SO. The two central signs, when applicable,
/// are part of the class and character identifiers and require no input coordinates.</remarks>
public sealed class OOddRepresentative
{
    /// <summary>Selected character family.</summary>
    public OOddCharacterFamily Character { get; }
    /// <summary>Selected rational class family.</summary>
    public OOddClassFamily Class { get; }
    /// <summary>Validated field size.</summary>
    public BigInteger FieldSize => Marks.FieldSize;
    /// <summary>Copied original eigenvalue turns of h in g = det(g) h.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Marks.Eigenvalues;
    /// <summary>Copied unreduced character exponents in SO input order.</summary>
    public IReadOnlyList<BigInteger> Exponents => Marks.Exponents;
    internal IsometryMarkedPoint Marks { get; }

    internal OOddRepresentative(OOddCharacterFamily row, OOddClassFamily column, int residue, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(fieldSize, residue);
        (Character, Class) = (row, column);
        Marks = new(row.Orthogonal, column.OrthogonalClass.Primary, fieldSize, eigenvalues, exponents);
    }
}
