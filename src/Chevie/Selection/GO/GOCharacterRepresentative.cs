using System.Numerics;

namespace Chevie;

/// <summary>An immutable GO ordinary family with its original unreduced determinant and multiplier starts.</summary>
/// <remarks>The connected and outer extension marks remain on Character; supplied omega is not silently reduced.</remarks>
public sealed class GOCharacterRepresentative
{
    private readonly Lazy<BigInteger> degree;
    /// <summary>Native GO family, including its full GSO restriction and Clifford choice.</summary>
    public GOCharacterFamily Character { get; }
    /// <summary>Compatible odd prime-power field size.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Copied original determinant starts followed by omega, in Character.Inputs order.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }
    /// <summary>Positive integral GO degree at this field.</summary>
    public BigInteger Degree => degree.Value;
    internal GOCharacterRepresentative(GOCharacterFamily character, BigInteger fieldSize, BigInteger[] exponents)
    {
        (Character, FieldSize, Exponents) = (character, fieldSize, Array.AsReadOnly(exponents));
        degree = new(() =>
        {
            var value = character.Degree.Evaluate(fieldSize);
            if (!value.IsInteger || value.Numerator.Sign <= 0) throw new ArithmeticException("Expected a positive integral GO degree.");
            return value.Numerator;
        });
    }
}
