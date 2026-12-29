using System.Numerics;

namespace Chevie;

/// <summary>An immutable marked point stored by one exponent and turn per free reciprocal orbit.</summary>
/// <remarks>The class and dual orbit order, connected labels and proper orientation are retained.
/// This record supplies formal marks and constructs no finite-field coordinates.</remarks>
public sealed class SOEvenRepresentative
{
    /// <summary>Selected character family and its field-scoped ID.</summary>
    public SOEvenCharacterFamily Character { get; }
    /// <summary>Selected class family and its connected representatives.</summary>
    public SOEvenClassFamily Class { get; }
    /// <summary>Validated field size.</summary>
    public BigInteger FieldSize => Marks.FieldSize;
    /// <summary>Copied rational turns in the named class chart, with no Frobenius or inversion relabeling.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Marks.Eigenvalues;
    /// <summary>Copied integer dual exponents in the character's declared orbit order.</summary>
    public IReadOnlyList<BigInteger> Exponents => Marks.Exponents;

    internal IsometryMarkedPoint Marks { get; }

    internal SOEvenRepresentative(SOEvenCharacterFamily row, SOEvenClassFamily column, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        (Character, Class) = (row, column);
        Marks = new(row, column.Class.Primary, fieldSize, eigenvalues, exponents);
    }
}
