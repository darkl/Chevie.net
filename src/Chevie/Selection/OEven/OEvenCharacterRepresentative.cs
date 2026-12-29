using System.Numerics;

namespace Chevie;

/// <summary>An immutable O±(2n,q) character with its validated free dual exponents.</summary>
public sealed class OEvenCharacterRepresentative
{
    private readonly Lazy<BigInteger> degree;
    /// <summary>Selected family including the SO restriction and Clifford choice.</summary>
    public OEvenCharacterFamily Character { get; }
    /// <summary>Odd prime power on the selected residue branch.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Original integer exponents in <see cref="OEvenCharacterFamily.Inputs"/> order.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }
    /// <summary>Positive integral irreducible degree at this field size.</summary>
    public BigInteger Degree => degree.Value;

    internal OEvenCharacterRepresentative(OEvenCharacterFamily character, BigInteger fieldSize, BigInteger[] exponents)
    {
        (Character, FieldSize, Exponents) = (character, fieldSize, Array.AsReadOnly(exponents));
        degree = new(() => JordanDegree.Evaluate(character.Degree, fieldSize));
    }
}
