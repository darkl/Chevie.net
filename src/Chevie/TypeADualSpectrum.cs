using System.Numerics;

namespace Chevie;

// Decorated dual Frobenius orbits from TsChevie's LinearCharacterDomain.ts
// and ScalarStabilizer.ts (MIT, see PROVENANCE.md).
internal class TypeADualSpectrum
{
    protected readonly Dictionary<int, BigInteger> moduli = [];
    protected readonly Dictionary<(int Degree, BigInteger Residue), (TypeADualFactor Factor, int Slot)> points = [];

    private readonly BigInteger determinantOrder;

    internal BigInteger CentralExponent { get; }

    internal TypeADualSpectrum(IReadOnlyList<TypeADualFactor> factors, BigInteger fieldSize,
        IReadOnlyList<BigInteger> exponents, bool unitary)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(fieldSize, new BigInteger(2));
        ArgumentNullException.ThrowIfNull(exponents);
        if (exponents.Count != factors.Count)
            throw new ArgumentException("Supply one exponent per dual orbit.", nameof(exponents));

        determinantOrder = unitary ? fieldSize + 1 : fieldSize - 1;
        var step = unitary ? -fieldSize : fieldSize;
        for (var i = 0; i < factors.Count; i++)
        {
            var factor = factors[i];
            if (!moduli.TryGetValue(factor.Degree, out var modulus))
            {
                modulus = BigInteger.Pow(fieldSize, factor.Degree) - (unitary && factor.Degree % 2 != 0 ? -1 : 1);
                moduli.Add(factor.Degree, modulus);
            }
            var residue = exponents[i] % modulus;
            if (residue.Sign < 0) residue += modulus;
            // Central action uses the supplied cyclic exponents. The dual chart
            // reverses even-period GU coordinates only for the orbit comparison.
            CentralExponent += factor.Multiplicity * residue;
            if (unitary && factor.Degree % 2 == 0 && !residue.IsZero) residue = modulus - residue;
            for (var j = 0; j < factor.Degree; j++)
            {
                if (!points.TryAdd((factor.Degree, residue), (factor, points.Count)))
                    throw new ArgumentException("Dual orbits must have their full periods and be disjoint.", nameof(exponents));
                residue = residue * step % modulus;
                if (residue.Sign < 0) residue += modulus;
            }
        }
    }

    // In the signed dual coordinates a determinant twist translates every
    // point by k / determinantOrder. The even GU periods were reversed above.
    // A twist preserves periods, so the image of one point determines k.
    internal int RestrictionIndex()
    {
        var steps = moduli.ToDictionary(p => p.Key, p => p.Value / determinantOrder);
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
            if (k.Sign < 0) k += determinantOrder;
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
