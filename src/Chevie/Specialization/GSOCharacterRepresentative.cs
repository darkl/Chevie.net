using System.Numerics;

namespace Chevie;

/// <summary>An immutable native GSO character family with its supplied unreduced marks at one odd field.</summary>
/// <remarks>This is character-side data. A class and an ordinary value sum are separate inputs.</remarks>
public sealed class GSOCharacterRepresentative
{
    private readonly Lazy<BigInteger> degree;
    /// <summary>The native family, including its connected extension and ordered SO restriction.</summary>
    public GSOCharacterFamily Character { get; }
    /// <summary>Validated odd prime-power size on the catalog's residue.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Original determinant starts followed by omega; no coordinate is silently reduced.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }
    /// <summary>Positive integer irreducible degree at this field.</summary>
    public BigInteger Degree => degree.Value;

    internal GSOCharacterRepresentative(GSOCharacterFamily character, BigInteger q, BigInteger[] digits)
    {
        (Character, FieldSize, Exponents) = (character, q, Array.AsReadOnly(digits));
        degree = new(() =>
        {
            var value = character.Degree.Evaluate(q);
            if (!value.IsInteger || value.Numerator.Sign <= 0) throw new ArithmeticException("Expected a positive integral GSO degree.");
            return value.Numerator;
        });
    }
}
