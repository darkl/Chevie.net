using System.Numerics;

namespace Chevie;

// Decorated dual Frobenius orbits from TsChevie's LinearCharacterDomain.ts
// and ScalarStabilizer.ts (MIT, see PROVENANCE.md).
internal sealed class GLCharacterSpectrum
{
    private readonly Dictionary<int, BigInteger> moduli = [];
    private readonly Dictionary<(int Degree, BigInteger Residue), (GLCharacterFactor Factor, int Slot)> points = [];
    private readonly BigInteger fieldSize;

    internal BigInteger CentralExponent { get; }

    internal GLCharacterSpectrum(IReadOnlyList<GLCharacterFactor> factors, BigInteger fieldSize,
        IReadOnlyList<BigInteger> exponents)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(fieldSize, new BigInteger(2));
        ArgumentNullException.ThrowIfNull(exponents);
        if (exponents.Count != factors.Count)
            throw new ArgumentException("Supply one exponent per dual orbit.", nameof(exponents));

        this.fieldSize = fieldSize;
        for (var i = 0; i < factors.Count; i++)
        {
            var factor = factors[i];
            if (!moduli.TryGetValue(factor.Degree, out var modulus))
            {
                modulus = BigInteger.Pow(fieldSize, factor.Degree) - 1;
                moduli.Add(factor.Degree, modulus);
            }
            var residue = exponents[i] % modulus;
            if (residue.Sign < 0) residue += modulus;
            CentralExponent += factor.Multiplicity * residue;
            for (var j = 0; j < factor.Degree; j++)
            {
                if (!points.TryAdd((factor.Degree, residue), (factor, points.Count)))
                    throw new ArgumentException("Dual orbits must have their full periods and be disjoint.", nameof(exponents));
                residue = residue * fieldSize % modulus;
            }
        }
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
