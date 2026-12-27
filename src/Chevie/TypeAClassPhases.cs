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

    // DeterminantJordanCounts.ts counts determinant cosets modulo contributions
    // of the individual Jordan blocks to the centralizer determinant.
    internal static int SplittingIndex(TypeAJordanData label, BigInteger fieldSize)
    {
        var order = label.Unitary ? fieldSize + 1 : fieldSize - 1;
        foreach (var p in label.Primary)
            foreach (var size in p.Partition)
                order = BigInteger.GreatestCommonDivisor(order, size);
        return (int)order;
    }

    // Sum all signed conjugates with their Jordan multiplicities in Q/Z.
    // Only their combined determinant must be one (TsChevie TypeACycles.ts).
    internal static (long Prime, int Exponent) ValidateDeterminantOne(TypeAJordanData label,
        BigInteger fieldSize, IReadOnlyList<Rational> phases, int labelPower)
    {
        var field = ValidateFieldSize(fieldSize);
        var spectrum = Spectrum(label, fieldSize, phases);
        var determinant = Rational.Zero;
        foreach (var (phase, primary) in spectrum) determinant += primary.Multiplicity * phase;
        if (!determinant.IsInteger)
            throw new ArgumentException("The product of the weighted norms must be one.", nameof(phases));
        if (labelPower >= SplittingIndex(label, fieldSize))
            throw new ArgumentOutOfRangeException("LabelPower", "The label is outside the rational class fibre.");
        return field;
    }

    internal static Rational ModuloOne(Rational x)
    {
        var residue = x.Numerator % x.Denominator;
        return new Rational(residue.Sign < 0 ? residue + x.Denominator : residue, x.Denominator);
    }

    // The original determinant and symplectic routes bound q itself.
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

    // FiniteField.ts bounds the characteristic, independently of the extension size.
    // Every proper power has a prime divisor of its exponent. For a large q,
    // take exact integer roots until the existing prime-power check applies.
    internal static void ValidateExtension(BigInteger fieldSize)
    {
        var q = fieldSize;
        while (q > (BigInteger.One << 53) - 1)
        {
            // Remove small characteristics directly, as in the reference.
            foreach (var p in new[] { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 })
            {
                if (q % p != 0) continue;
                while (q % p == 0) q /= p;
                if (q.IsOne) return;
                throw new ArgumentOutOfRangeException(nameof(fieldSize), "A prime power is required.");
            }
            q = ProperRoot(q);
            if (q.IsZero)
                throw new ArgumentOutOfRangeException(nameof(fieldSize), "Expected a prime power of characteristic at most 2^53 − 1.");
        }
        TypeAClassPhases.ValidateFieldSize(q);
    }

    private static BigInteger ProperRoot(BigInteger q)
    {
        var bits = checked((int)q.GetBitLength());
        for (var d = 2; 5L * d < bits; d++)
        {
            if (!IsPrime(d)) continue;
            var low = new BigInteger(41);
            var high = BigInteger.One << ((bits - 1) / d + 1);
            while (low < high)
            {
                var mid = (low + high) >> 1;
                var power = BigInteger.Pow(mid, d);
                if (power == q) return mid;
                if (power < q) low = mid + 1;
                else high = mid;
            }
        }
        return BigInteger.Zero;

        static bool IsPrime(int n)
        {
            for (var p = 2; p <= n / p; p++)
                if (n % p == 0) return false;
            return true;
        }
    }
}
