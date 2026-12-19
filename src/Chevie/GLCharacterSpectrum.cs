using System.Numerics;

namespace Chevie;

// Ordered slots use the validated GL spectrum.
internal sealed class GLCharacterSpectrum : TypeADualSpectrum
{
    internal GLCharacterSpectrum(IReadOnlyList<GLCharacterFactor> factors, BigInteger fieldSize,
        IReadOnlyList<BigInteger> exponents)
        : base(factors.Select(f => f.Data).ToArray(), fieldSize, exponents, unitary: false)
    {
    }

    // Restore the original factor and Frobenius order independently of dictionary traversal.
    // Only ordered constituents need the exact phases of all validated slots.
    internal Rational[] SlotPhases()
    {
        var phases = new Rational[points.Count];
        foreach (var ((degree, residue), point) in points)
            phases[point.Slot] = new Rational(residue, moduli[degree]);
        return phases;
    }
}
