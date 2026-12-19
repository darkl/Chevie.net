namespace Chevie;

// Odd-characteristic type C symbols and Jordan inversion follow TsChevie,
// Chevie.jl Symbols.jl and weylbc.jl. Jean Michel & Goetz Pfeiffer (C) 1994–2012.
// Copyright (c) 2025 Jean Michel and contributors, (c) 2026 Elad Zelingher.
// MIT licenses and file references are listed in PROVENANCE.md.
internal static class SymplecticSpringer
{
    internal sealed record Support(int[] Partition, int Dimension, int Order, int Offset);
    internal sealed record LocalSystem(Support Support, int Mask);
    internal sealed record Series(int Rank, Bipartition[] Labels, LocalSystem[] Systems);
    private sealed record Symbol(Series Series, int Index, int[] Top, int[] Union, int[] Intersection);

    // X^(1,1) has signed defects 1, -1, 3, -3, ... . The corresponding
    // cuspidal ranks are the triangular numbers 0, 1, 3, 6, ... .
    internal static (Series[] Series, Support[] Supports) Build(int rank, SignedCharacters weyl)
    {
        var series = new List<Series>();
        var symbols = new List<Symbol>();
        for (var j = 0; j * (j + 1) / 2 <= rank; j++)
        {
            var relativeRank = rank - j * (j + 1) / 2;
            var defect = j % 2 == 0 ? j + 1 : -j;
            var pairs = weyl.Bipartitions(relativeRank);
            var block = new Series(relativeRank, pairs, new LocalSystem[pairs.Length]);
            series.Add(block);
            for (var i = 0; i < pairs.Length; i++)
            {
                var (first, second) = pairs[i];
                if (defect < 0) (first, second) = (second, first);
                var bottomLength = Math.Max(second.Length, first.Length - defect);
                var top = Row(first, bottomLength + defect, 0);
                var bottom = Row(second, bottomLength, 1);
                symbols.Add(new(block, i, top, top.Union(bottom).Order().ToArray(),
                    top.Intersect(bottom).ToArray()));
            }
        }

        // Equal multisets of entries give one geometric support. CHEVIE
        // orders supports lexicographically by union, then intersection.
        var compare = Comparer<int[]>.Create((a, b) => a.AsSpan().SequenceCompareTo(b));
        var groups = symbols.GroupBy(s => (string.Join(',', s.Union), string.Join(',', s.Intersection)))
            .OrderBy(g => g.First().Union, compare).ThenBy(g => g.First().Intersection, compare);
        var supports = new List<Support>();
        var offset = 0;
        foreach (var group in groups)
        {
            var representative = group.First();
            var entries = representative.Union.Concat(representative.Intersection).Order().ToArray();
            // The distinguished symbol interleaves the two rows in increasing order.
            var top = entries.Where((_, i) => i % 2 == 0).ToHashSet();
            var singles = representative.Union.Except(representative.Intersection).Order().ToArray();
            var intervals = new List<List<int>>();
            foreach (var x in singles)
            {
                if (intervals.Count == 0 || x > intervals[^1][^1] + 1) intervals.Add([]);
                intervals[^1].Add(x);
            }
            // The interval containing zero is fixed. Each other interval
            // supplies one independent generator of the component group.
            var active = intervals.Where(interval => interval[0] != 0).ToArray();
            var support = new Support(JordanPartition(entries), FiberDimension(entries), group.Count(), offset);
            var masks = new HashSet<int>();
            foreach (var symbol in group)
            {
                var mask = 0;
                foreach (var interval in active)
                {
                    var flipped = interval.Any(x => symbol.Top.Contains(x) != top.Contains(x));
                    mask = checked(2 * mask + (flipped ? 1 : 0));
                }
                if (mask >= support.Order || !masks.Add(mask))
                    throw new ArithmeticException("Invalid symplectic component character.");
                symbol.Series.Systems[symbol.Index] = new(support, mask);
            }
            supports.Add(support);
            offset += support.Order;
        }
        if (offset != symbols.Count) throw new ArithmeticException("Incomplete Springer correspondence.");
        return (series.ToArray(), supports.ToArray());
    }

    private static int[] Row(int[] parts, int length, int shift)
    {
        var row = new int[length];
        for (var i = 0; i < length; i++)
            row[i] = 2 * i + shift + (length - i <= parts.Length ? parts[length - i - 1] : 0);
        return row;
    }

    private static int FiberDimension(int[] entries)
    {
        long m = entries.Length / 2;
        var sum = entries.Reverse().Select((x, i) => (long)x * i).Sum();
        return checked((int)(sum - m * (m - 1) * (4 * m + 1) / 3 - m * m));
    }

    // A repeated symbol entry encodes a pair of equal odd Jordan blocks.
    private static int[] JordanPartition(int[] entries)
    {
        var parts = new List<int>();
        for (var i = 0; i < entries.Length; i++)
        {
            var part = 2 * (entries[i] - i);
            if (i + 1 < entries.Length && entries[i + 1] == entries[i])
            {
                parts.Add(part - 1);
                parts.Add(part - 1);
                i++;
            }
            else if (part != 0) parts.Add(part);
        }
        return parts.OrderDescending().ToArray();
    }
}
