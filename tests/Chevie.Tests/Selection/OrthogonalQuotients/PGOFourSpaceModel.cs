using System.Numerics;

namespace Chevie.Tests;

// Independent degree inventories from PGL₂ and the action on the two rulings.
internal static class PGOFourSpaceModel
{
    internal static IReadOnlyDictionary<BigInteger, BigInteger> Degrees(int q, int witt)
    {
        var counts = new Dictionary<BigInteger, BigInteger>();
        void Add(int d, int n)
        {
            if (n > 0) counts[d] = counts.GetValueOrDefault(d) + n;
        }
        if (witt == 1)
        {
            // PGL2(q) wr S2. Each diagonal tensor has two extensions. Off the
            // diagonal there is one induced row per unordered pair.
            var degrees = new[] { 1, 1, q, q }.Concat(Enumerable.Repeat(q + 1, (q - 3) / 2))
                .Concat(Enumerable.Repeat(q - 1, (q - 1) / 2)).ToArray();
            for (var i = 0; i < degrees.Length; i++)
            {
                Add(degrees[i] * degrees[i], 2);
                for (var j = 0; j < i; j++) Add(2 * degrees[i] * degrees[j], 1);
            }
        }
        else
        {
            // PGL2(q²) extended by q-Frobenius. On either torus a parameter
            // modulo inversion is fixed just when qk = ±k modulo its order.
            var field = q * q;
            Add(1, 4); Add(field, 4);
            foreach (var sign in new[] { 1, -1 })
            {
                var period = field - sign;
                var fixedRows = Enumerable.Range(1, period / 2 - 1)
                    .Count(k => (q - 1) * k % period == 0 || (q + 1) * k % period == 0);
                Add(field + sign, 2 * fixedRows);
                Add(2 * (field + sign), (period / 2 - 1 - fixedRows) / 2);
            }
        }
        return counts;
    }
}
