using System.Numerics;

namespace Chevie;

internal static class SelectorFields
{
    internal static void CharacteristicTwo(BigInteger fieldSize)
    {
        if (PrimePower.Validate(fieldSize).Characteristic != 2)
            throw new ArgumentOutOfRangeException(nameof(fieldSize), "A power of two is required.");
    }

    internal static void OddResidue(BigInteger fieldSize, int residue)
    {
        ReciprocalFamilySelector.ValidateField(fieldSize);
        if (fieldSize % 4 != residue)
            throw new ArgumentOutOfRangeException(nameof(fieldSize), "The field is outside the selected residue branch.");
    }

    internal static bool AdmitsOddResidue(BigInteger fieldSize, int residue) =>
        !PrimePower.Validate(fieldSize).Characteristic.IsEven && fieldSize % 4 == residue;
}
