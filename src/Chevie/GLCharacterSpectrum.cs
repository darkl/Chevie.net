using System.Numerics;

namespace Chevie;

// Split determinant twists and ordered slots use the validated GL spectrum.
internal sealed class GLCharacterSpectrum : TypeADualSpectrum
{
    private readonly BigInteger fieldSize;

    internal GLCharacterSpectrum(IReadOnlyList<GLCharacterFactor> factors, BigInteger fieldSize,
        IReadOnlyList<BigInteger> exponents)
        : base(factors.Select(f => f.Data).ToArray(), fieldSize, exponents, unitary: false)
    {
        this.fieldSize = fieldSize;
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

    // A rational determinant twist commutes with Frobenius, preserving each period d.
    // It adds k * (q^d - 1)/(q - 1) to the exponent in that orbit. The image of
    // one point determines k modulo q - 1, so only the supplied points need testing.
    internal int RestrictionIndex()
    {
        var steps = moduli.ToDictionary(p => p.Key, p => p.Value / (fieldSize - 1));
        var first = points.Keys.First();
        var count = 0;
        foreach (var target in points.Keys)
        {
            if (target.Degree != first.Degree) continue;
            var k = BigInteger.DivRem(target.Residue - first.Residue, steps[first.Degree], out var remainder);
            if (remainder.IsZero && PreservesPartitions(k)) count++;
        }
        return count;

        bool PreservesPartitions(BigInteger k)
        {
            if (k.Sign < 0) k += fieldSize - 1;
            foreach (var ((degree, residue), point) in points)
            {
                var shifted = (residue + k * steps[degree]) % moduli[degree];
                if (!points.TryGetValue((degree, shifted), out var other) ||
                    !point.Factor.Partition.SequenceEqual(other.Factor.Partition)) return false;
            }
            return true;
        }
    }
}
