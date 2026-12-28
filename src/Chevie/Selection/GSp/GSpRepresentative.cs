using System.Numerics;

namespace Chevie;

/// <summary>An immutable marked GSp character/class pair stored without finite-field coordinates.</summary>
/// <remarks>All free dual digits, omega and named class turns retain their supplied origins.
/// The multiplier, chosen root and rational-label tuple remain coupled.</remarks>
public sealed class GSpRepresentative
{
    /// <summary>Selected character family, including its native replay ID.</summary>
    public GSpCharacterFamily Character { get; }
    /// <summary>Selected class family, including its native replay ID and branch.</summary>
    public GSpClassFamily Class { get; }
    /// <summary>Validated odd prime-power field size.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Copied, case-sensitive rational class turns.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues { get; }
    /// <summary>Copied unreduced dual digits, with omega last.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }

    internal GSpRepresentative(GSpCharacterCatalog catalog, GSpCharacterFamily row, GSpClassFamily column,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        (Character, Class, FieldSize) = (row, column, fieldSize);
        var (values, digits) = GSpValueDomain.Marked(catalog, row, column.Class, fieldSize, eigenvalues, exponents, column.Inputs);
        Eigenvalues = values;
        Exponents = Array.AsReadOnly(digits);
    }
}
