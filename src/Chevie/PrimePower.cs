using System.Numerics;

namespace Chevie;

// Exact field validation from TsChevie's algebra/FiniteField.ts (MIT, see PROVENANCE.md).
// Counting needs only the prime and exponent. Native evaluators can impose
// separate bounds on the characteristic or field size at their entry points.
internal sealed record PrimePower(BigInteger Size, BigInteger Characteristic, int Exponent)
{
    private static readonly int[] Bases = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    private static readonly BigInteger TwelveBaseBound = BigInteger.Parse("318665857834031151167461");
    internal static readonly BigInteger MaxNativePrime = (BigInteger.One << 53) - 1;
    private static volatile PrimePower? previous;

    internal static PrimePower Validate(BigInteger fieldSize, bool native = false)
    {
        if (fieldSize < 2) throw Invalid();
        var cached = previous;
        if (cached?.Size == fieldSize)
        {
            if (native && cached.Characteristic > MaxNativePrime) throw Invalid();
            return cached;
        }

        var q = fieldSize;
        var exponent = 1;
        foreach (var p in Bases)
        {
            if (q % p != 0) continue;
            q /= p;
            while (q % p == 0)
            {
                q /= p;
                exponent++;
            }
            if (!q.IsOne) throw Invalid();
            return previous = new(fieldSize, p, exponent);
        }

        while (ProperRoot(q) is { } root)
        {
            q = root.Value;
            exponent = checked(exponent * root.Degree);
        }
        if ((native && q > MaxNativePrime) || !IsPrimeBase(q)) throw Invalid();
        return previous = new(fieldSize, q, exponent);

        ArgumentOutOfRangeException Invalid() => new(nameof(fieldSize), native
            ? "Expected a prime power with characteristic at most 2^53 − 1."
            : "Expected a prime power of at least two.");
    }

    // A proper power has a prime divisor of its exponent. After removing
    // small characteristics every possible base is at least 41 > 2^5.
    private static (BigInteger Value, int Degree)? ProperRoot(BigInteger q)
    {
        var bits = checked((int)q.GetBitLength());
        for (var d = 2; 5L * d < bits; d++)
        {
            if (!PrimeDegree(d)) continue;
            var low = new BigInteger(41);
            var high = BigInteger.One << ((bits - 1) / d + 1);
            while (low < high)
            {
                var mid = (low + high) >> 1;
                var power = BigInteger.Pow(mid, d);
                if (power == q) return (mid, d);
                if (power < q) low = mid + 1;
                else high = mid;
            }
        }
        return null;

        static bool PrimeDegree(int n)
        {
            for (var p = 2; p <= n / p; p++)
                if (n % p == 0) return false;
            return true;
        }
    }

    // Sorenson and Webster, Theorem 1.1 (arXiv:1509.00864). The first
    // twelve strong tests are conclusive strictly below the bound.
    private static bool IsPrimeBase(BigInteger n)
    {
        var odd = n - 1;
        var shifts = 0;
        while (odd.IsEven)
        {
            odd >>= 1;
            shifts++;
        }
        foreach (var b in Bases)
            if (!Passes(b)) return false;
        if (n < TwelveBaseBound) return true;

        // Additional witnesses may reject composites early. Above the proved
        // range only exact trial division can accept a candidate here.
        if (!Passes(41) || !Passes(43)) return false;
        for (var p = new BigInteger(41); p * p <= n; p += 2)
            if (n % p == 0) return false;
        return true;

        bool Passes(int b)
        {
            var x = BigInteger.ModPow(b, odd, n);
            if (x.IsOne || x == n - 1) return true;
            for (var i = 1; i < shifts; i++)
            {
                x = x * x % n;
                if (x == n - 1) return true;
                if (x.IsOne) break;
            }
            return false;
        }
    }
}
