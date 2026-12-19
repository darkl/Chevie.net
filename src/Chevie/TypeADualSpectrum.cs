using System.Numerics;

namespace Chevie;

// Decorated dual Frobenius orbits from TsChevie's LinearCharacterDomain.ts
// and ScalarStabilizer.ts (MIT, see PROVENANCE.md).
internal class TypeADualSpectrum
{
    protected readonly Dictionary<int, BigInteger> moduli = [];
    protected readonly Dictionary<(int Degree, BigInteger Residue), (TypeADualFactor Factor, int Slot)> points = [];

    internal BigInteger CentralExponent { get; }

    internal TypeADualSpectrum(IReadOnlyList<TypeADualFactor> factors, BigInteger fieldSize,
        IReadOnlyList<BigInteger> exponents, bool unitary)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(fieldSize, new BigInteger(2));
        ArgumentNullException.ThrowIfNull(exponents);
        if (exponents.Count != factors.Count)
            throw new ArgumentException("Supply one exponent per dual orbit.", nameof(exponents));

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
}
