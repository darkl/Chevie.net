using System.Numerics;

namespace Chevie;

// EigenvalueSpecialization.ts (MIT, PROVENANCE.md). Squaring is invertible
// on F_q^× at even q. Keep this operation shared by chart validation and
// formal argument evaluation so neither introduces an order-two phase.
internal static class CharacteristicTwoMultiplier
{
    internal static Rational Root(BigInteger q, Rational multiplier, string? parameterName = null)
    {
        if (!q.IsEven)
            throw new ArgumentException("The unique root requires an even field and a base-field multiplier.", parameterName);
        if (!(multiplier * (q - 1)).IsInteger)
            throw new ArgumentException(parameterName is null ?
                "The unique root requires an even field and a base-field multiplier." :
                "The multiplier must belong to the base-field multiplicative group.", parameterName);
        return TypeAClassPhases.ModuloOne(multiplier * (q / 2));
    }
}
