using System.Numerics;

namespace Chevie;

/// <summary>An immutable supplied PGSp lift, with its rational marks and dependent center-trivial exponent.</summary>
/// <remarks>Scaling a lift transports mu by the square of the scalar, and rho and every free
/// eigenvalue by that scalar. The scalar-order stratum retains all Jordan decorations.</remarks>
public sealed class PGSpRepresentative
{
    internal GSpMarkedPoint Marked { get; }
    /// <summary>Center-trivial character branch and native replay ID.</summary>
    public PGSpCharacterFamily Character { get; }
    /// <summary>Projective rational class family and scalar stabilizer.</summary>
    public PGSpClassFamily Class { get; }
    /// <summary>Validated odd prime-power field size.</summary>
    public BigInteger FieldSize => Marked.FieldSize;
    /// <summary>Copied named rational turns on the supplied GSp lift.</summary>
    public IReadOnlyDictionary<string, Rational> Eigenvalues => Marked.Values;
    /// <summary>Copied unreduced free determinant starts.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }
    /// <summary>The unreduced omega exponent determined by the full scalar-center equation.</summary>
    public BigInteger MultiplierExponent { get; }

    internal PGSpRepresentative(GSpCharacterCatalog cover, PGSpCharacterFamily row, PGSpClassFamily column,
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        (Character, Class) = (row, column);
        ArgumentNullException.ThrowIfNull(exponents);
        SelectorFields.OddResidue(fieldSize, cover.QMod4);
        var digits = exponents.ToArray();
        MultiplierExponent = row.Omega(fieldSize, digits);
        Marked = GSpValueDomain.Marked(cover, row.Lift, column.Lift, fieldSize,
            eigenvalues, [.. digits, MultiplierExponent], column.Inputs);
        PGSpScalarAction.Validate(column, fieldSize, Marked.Values);
        Exponents = Array.AsReadOnly(digits);
    }
}
