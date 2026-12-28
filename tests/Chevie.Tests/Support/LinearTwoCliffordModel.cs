using System.Numerics;

namespace Chevie.Tests;

// Independent GL2 character parameters, retaining the cyclic labels needed by graph action.
// No matrix group, finite-field coordinates or logarithms are enumerated.
internal static class LinearTwoCliffordModel
{
    private readonly record struct Row(int Kind, int A, int B = 0)
    {
        internal int Degree(int field) => Kind switch { 0 => 1, 1 => field, 2 => field + 1, _ => field - 1 };
        internal int Weight(int field) => Mod(Kind switch { 0 or 1 => 2L * A, 2 => (long)A + B, _ => A }, field - 1);
        internal Row Scale(int scale, int field)
        {
            if (Kind == 3)
            {
                var modulus = field * field - 1;
                var c = Mod((long)A * scale, modulus);
                return new(Kind, Math.Min(c, Mod((long)c * field, modulus)));
            }
            var a = Mod((long)A * scale, field - 1);
            if (Kind != 2) return new(Kind, a);
            var b = Mod((long)B * scale, field - 1);
            return new(Kind, Math.Min(a, b), Math.Max(a, b));
        }
    }

    internal static Dictionary<BigInteger, BigInteger> Split(int q)
    {
        // (GL2(q) x GL2(q))/common scalars, extended by inverse-transpose swap.
        var rows = Linear(q).ToArray();
        var seen = new HashSet<(Row, Row)>();
        var result = new Dictionary<BigInteger, BigInteger>();
        foreach (var a in rows)
            foreach (var b in rows)
            {
                if ((a.Weight(q) + b.Weight(q)) % (q - 1) != 0 || !seen.Add((a, b))) continue;
                var mate = (b.Scale(-1, q), a.Scale(-1, q));
                seen.Add(mate);
                var fixedRow = mate == (a, b);
                Add(result, (BigInteger)a.Degree(q) * b.Degree(q) * (fixedRow ? 1 : 2), fixedRow ? 2 : 1);
            }
        return result;
    }

    internal static Dictionary<BigInteger, BigInteger> Nonsplit(int q)
    {
        // GL2(q²)/U1 on Hermitian matrices, extended by q-Frobenius.
        var field = q * q;
        var seen = new HashSet<Row>();
        var result = new Dictionary<BigInteger, BigInteger>();
        foreach (var row in Linear(field))
        {
            if (row.Weight(field) % (q + 1) != 0 || !seen.Add(row)) continue;
            var mate = row.Scale(q, field);
            seen.Add(mate);
            var fixedRow = row == mate;
            Add(result, row.Degree(field) * (fixedRow ? 1 : 2), fixedRow ? 2 : 1);
        }
        return result;
    }

    private static IEnumerable<Row> Linear(int field)
    {
        var period = field - 1;
        for (var a = 0; a < period; a++) { yield return new(0, a); yield return new(1, a); }
        for (var a = 0; a < period; a++)
            for (var b = a + 1; b < period; b++) yield return new(2, a, b);
        var full = field * field - 1;
        for (var c = 0; c < full; c++)
            if (c < Mod((long)c * field, full)) yield return new(3, c);
    }

    private static int Mod(long value, int modulus) => (int)((value % modulus + modulus) % modulus);
    private static void Add(Dictionary<BigInteger, BigInteger> result, BigInteger degree, int count) =>
        result[degree] = result.GetValueOrDefault(degree) + count;
}
