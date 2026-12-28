using System.Numerics;

namespace Chevie;

// GSOExchangeSign.ts (MIT, PROVENANCE.md).
// The split seeds fix heights zero and two. Higher even heights are selected by
// 2-integrality at formal q=1, using the same orthogonal Green and Fourier data.
internal static class GSOExchangeSign
{
    private static readonly Dictionary<int, int> Signs = new() { [0] = 1, [2] = -1 };

    internal static int Sign(int height, int budget)
    {
        lock (Signs)
        {
            if (Signs.TryGetValue(height, out var known)) return known;
            if (height < 0 || height % 2 != 0) throw new ArgumentOutOfRangeException(nameof(height));
            var rank = checked(height * height / 2);
            var partition = Enumerable.Range(0, height).Select(i => 2 * (height - i) - 1).ToArray();
            var block = OrthogonalBlockChoice.Enumerate(rank, 1).First(b => b.Partition.SequenceEqual(partition) &&
                b.Data!.Classes[b.Columns[0]].Component == 0);
            var even = Enumerable.Range(0, height).Select(i => 2 * i).ToArray();
            var columns = new SpSymbolFourier(even.Select(i => i + 1).ToArray(), even).Columns(budget).ToArray();
            var lower = Rational.Zero;
            var weyl = new SignedCharacters();
            var green = new OrthogonalGreen();
            for (var d = 0; d < height; d += 2)
            {
                var pairs = columns.Where(c => c.Index == d).Select(c => c.Pair).ToArray();
                foreach (var pair in weyl.Bipartitions(rank - d * d / 2))
                {
                    if (d == 0 && pair.Negative.Length % 2 != 0) continue;
                    var doubled = new Bipartition(pair.Positive.Select(i => 2 * i).ToArray(), pair.Negative.Select(i => 2 * i).ToArray());
                    var trace = pairs.Aggregate(BigInteger.Zero, (sum, p) => sum + weyl.Character(p, doubled));
                    if (trace.IsZero) continue;
                    var value = d == 0 ? green.PrincipalTransports(block, pair.SignedLengths()).Direct :
                        green.Value(block, d, pair.SignedLengths());
                    lower += new Rational(trace * Sign(d, budget), pair.Centralizer()) * value.Evaluate(1);
                }
            }
            var denominator = BigInteger.One << (height - 1);
            var candidates = new[] { 1, -1 }.Where(s => !((lower + s) / new Rational(denominator)).Denominator.IsEven).ToArray();
            if (candidates.Length != 1) throw new ArithmeticException("The orthogonal special row must determine one exchange sign.");
            return Signs[height] = candidates[0];
        }
    }
}
