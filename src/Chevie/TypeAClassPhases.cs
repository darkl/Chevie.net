using System.Numerics;

namespace Chevie;

// Supplied additive phases in Q/Z for rational Jordan labels. The signed d-th
// return checks field membership for GL and even GU periods. For odd GU periods
// it checks (q^d + 1)x = 0, which also gives membership in the degree-2d field.
internal static class TypeAClassPhases
{
    internal static Dictionary<Rational, TypeAPrimary> Spectrum(TypeAJordanData label,
        BigInteger fieldSize, IReadOnlyList<Rational> phases)
    {
        ArgumentNullException.ThrowIfNull(phases);
        var primary = label.Primary;
        if (phases.Count != primary.Count)
            throw new ArgumentException("Supply one phase per primary orbit.", nameof(phases));

        var step = label.Unitary ? -fieldSize : fieldSize;
        var spectrum = new Dictionary<Rational, TypeAPrimary>();
        for (var i = 0; i < primary.Count; i++)
        {
            var p = primary[i];
            var start = ModuloOne(phases[i]);
            var phase = start;
            for (var j = 0; j < p.Degree; j++)
            {
                if (!spectrum.TryAdd(phase, p))
                    throw new ArgumentException("Primary orbits must have full periods and be disjoint.", nameof(phases));
                phase = ModuloOne(step * phase);
            }
            if (phase != start)
                throw new ArgumentException("The phase does not satisfy its declared Frobenius period.", nameof(phases));
        }
        return spectrum;
    }

    internal static Rational ModuloOne(Rational x)
    {
        var residue = x.Numerator % x.Denominator;
        return new Rational(residue.Sign < 0 ? residue + x.Denominator : residue, x.Denominator);
    }

    // Match the exact integer domain of TsChevie's algebra/FiniteField.ts.
    internal static (long Prime, int Exponent) ValidateFieldSize(BigInteger fieldSize)
    {
        if (fieldSize < 2 || fieldSize > (BigInteger.One << 53) - 1)
            throw new ArgumentOutOfRangeException(nameof(fieldSize));
        var q = (long)fieldSize;
        long p = 2;
        if (q % 2 != 0)
        {
            p = 3;
            while (p * p <= q && q % p != 0) p += 2;
            if (p * p > q) return (q, 1);
        }
        var exponent = 0;
        while (q % p == 0)
        {
            q /= p;
            exponent++;
        }
        if (q != 1) throw new ArgumentOutOfRangeException(nameof(fieldSize), "A prime power is required.");
        return (p, exponent);
    }
}
