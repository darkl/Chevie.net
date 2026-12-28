using System.Numerics;

namespace Chevie;

// Waldspurger §2.1 via TsChevie ClassicalSymbolExpansion.ts (MIT, see PROVENANCE.md).
// The odd symbol at +1 identifies transposes. The even symbol at −1 keeps both orders.
internal sealed class SpSymbolFourier
{
    private readonly int[] singles;
    private readonly int[] doubles;
    private readonly IReadOnlyList<int> upper;

    internal static SpSymbolFourier RankZero { get; } = new([0], []);
    internal bool IsUniform => singles.Length <= 2;

    internal SpSymbolFourier(IReadOnlyList<int> upper, IReadOnlyList<int> lower)
    {
        this.upper = upper;
        doubles = upper.Intersect(lower).ToArray();
        singles = upper.Concat(lower).Except(doubles).Order().ToArray();
    }

    // Try the upper row first for each single in increasing order. The
    // alternating reference subset starts at the largest single.
    internal IEnumerable<(Bipartition Pair, int Index, Rational Weight)> Columns(int maximumTerms)
    {
        var count = singles.Length;
        var odd = count % 2;
        if (count >= 32 || (1 << (count - odd)) > maximumTerms)
            throw new InvalidOperationException("The Fourier family exceeds maximumTerms.");
        var denominator = 1 << (count / 2);
        var reference = 0u;
        var original = 0u;
        for (var i = 0; i < count; i++)
        {
            reference = (reference << 1) | (uint)((count - i) % 2);
            original = (original << 1) | (upper.Contains(singles[i]) ? 1u : 0u);
        }
        original ^= reference;
        for (var mask = (1L << count) - 1; mask >= 0; mask--)
        {
            // The row-length difference is 2a + 1 on the positive side
            // and 2b on the negative side. Only b may be negative.
            var index = BitOperations.PopCount((uint)mask) - (count + odd) / 2;
            if (odd != 0 && index < 0) continue;
            var top = doubles.ToList();
            var bottom = doubles.ToList();
            for (var i = 0; i < count; i++)
                ((mask & (1L << (count - 1 - i))) != 0 ? top : bottom).Add(singles[i]);
            // For the two subsets M and N relative to the alternating row,
            // the Fourier sign is (−1)^(|M||N| + |M ∩ N|).
            var dual = (uint)mask ^ reference;
            var parity = BitOperations.PopCount(original) * BitOperations.PopCount(dual)
                + BitOperations.PopCount(original & dual);
            if (index < 0) (top, bottom) = (bottom, top);
            yield return (new(Partition(top), Partition(bottom)), index, new Rational(parity % 2 == 0 ? 1 : -1, denominator));
        }
    }

    internal static int[] Partition(IEnumerable<int> row) =>
        row.Order().Select((entry, i) => entry - i).Where(x => x > 0).Reverse().ToArray();
}
