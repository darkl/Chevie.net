namespace Chevie;

internal enum SymplecticFamily { SpOdd, SpCharacteristicTwo, GSpOdd }

// Type C symbols and Jordan inversion follow TsChevie,
// Chevie.jl Symbols.jl and weylbc.jl. Jean Michel & Goetz Pfeiffer (C) 1994–2012.
// Copyright (c) 2025 Jean Michel and contributors, (c) 2026 Elad Zelingher.
// MIT licenses and file references are listed in PROVENANCE.md.
internal static class SymplecticSpringer
{
    internal sealed record Support(int[] Partition, int[] EpsilonZeroParts, int Dimension, int Order, int Offset);
    internal sealed record LocalSystem(Support Support, int Mask);
    internal sealed record Series(int Rank, Bipartition[] Labels, LocalSystem[] Systems);
    private sealed record Symbol(Series Series, int Index, int[] Top, int[] Union, int[] Intersection);

    // In signed defect order 1, -1, 3, -3, ... the cuspidal ranks are
    // s*j*(j+1)/2. Odd characteristic uses XSP(2,1) and characteristic
    // two uses XSP(4,2), with row spacing rho and lower-row offset s.
    internal static (Series[] Series, Support[] Supports) Build(int rank, SignedCharacters weyl,
        SymplecticFamily family)
    {
        var characteristicTwo = family == SymplecticFamily.SpCharacteristicTwo;
        var s = characteristicTwo ? 2 : 1;
        var rho = 2 * s;
        var series = new List<Series>();
        var symbols = new List<Symbol>();
        for (var j = 0; s * j * (j + 1) / 2 <= rank; j++)
        {
            var relativeRank = rank - s * j * (j + 1) / 2;
            // GSp has connected center. Only series with trivial action of
            // the Sp center descend, exactly those with even cuspidal rank.
            if (family == SymplecticFamily.GSpOdd && (rank - relativeRank) % 2 != 0) continue;
            var defect = j % 2 == 0 ? j + 1 : -j;
            var pairs = weyl.Bipartitions(relativeRank);
            var block = new Series(relativeRank, pairs, new LocalSystem[pairs.Length]);
            series.Add(block);
            for (var i = 0; i < pairs.Length; i++)
            {
                var (top, bottom) = pairs[i].SymbolRows(defect, step: rho, lowerShift: s);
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
                if (intervals.Count == 0 || x - intervals[^1][^1] >= rho) intervals.Add([]);
                intervals[^1].Add(x);
            }
            // Intervals beginning below s are fixed. Each remaining
            // interval gives one generator before the central quotient.
            var active = intervals.Where(interval => interval[0] >= s).ToArray();
            var (partition, marked) = characteristicTwo
                ? CharacteristicTwoPartition(entries)
                : (JordanPartition(entries), Array.Empty<int>());
            var support = new Support(partition, marked, FiberDimension(entries, s), group.Count(), offset);
            var systems = group.ToArray();
            var masks = systems.Select(symbol =>
            {
                var mask = 0;
                foreach (var interval in active)
                {
                    var flipped = interval.Any(x => symbol.Top.Contains(x) != top.Contains(x));
                    mask = checked(2 * mask + (flipped ? 1 : 0));
                }
                return mask;
            }).ToArray();
            if (family == SymplecticFamily.GSpOdd)
                masks = QuotientCharacters(masks, active.Length);
            if (masks.Any(mask => mask >= support.Order) || masks.Distinct().Count() != support.Order)
                throw new ArithmeticException("Invalid symplectic component characters.");
            for (var i = 0; i < systems.Length; i++)
                systems[i].Series.Systems[systems[i].Index] = new(support, masks[i]);
            supports.Add(support);
            offset += support.Order;
        }
        if (offset != symbols.Count) throw new ArithmeticException("Incomplete Springer correspondence.");
        return (series.ToArray(), supports.ToArray());
    }

    // The retained characters form the full dual of the quotient. A new
    // generator is independent precisely when it doubles the number of
    // distinct restrictions. Scan in interval order to preserve CHEVIE's
    // component labels, packing the first generator into the highest bit.
    private static int[] QuotientCharacters(int[] masks, int width)
    {
        var projected = new int[masks.Length];
        var order = 1;
        for (var bit = width - 1; bit >= 0 && order < masks.Length; bit--)
        {
            var candidate = masks.Select((mask, i) => 2 * projected[i] + ((mask >> bit) & 1)).ToArray();
            if (candidate.Distinct().Count() != 2 * order) continue;
            projected = candidate;
            order *= 2;
        }
        return projected;
    }

    private static int FiberDimension(int[] entries, int s)
    {
        long m = entries.Length / 2;
        var sum = entries.Reverse().Select((x, i) => (long)x * i).Sum();
        return checked((int)(sum - s * (m * (m - 1) * (4 * m + 1) / 3 + m * m)));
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

    // In XSP(4,2), adjacent entries at distance one give equal odd
    // blocks. Coincident entries give equal even blocks with epsilon zero.
    private static (int[] Partition, int[] Marked) CharacteristicTwoPartition(int[] entries)
    {
        var parts = new List<int>();
        var marked = new List<int>();
        for (var i = 0; i < entries.Length; i++)
        {
            var part = 2 * (entries[i] - 2 * i);
            if (i + 1 < entries.Length && entries[i + 1] <= entries[i] + 1)
            {
                var equal = entries[i + 1] == entries[i];
                part -= equal ? 2 : 1;
                i++;
                if (part == 0) continue;
                if (equal) marked.Add(part);
                parts.Add(part);
                parts.Add(part);
            }
            else if (part != 0) parts.Add(part);
        }
        return (parts.OrderDescending().ToArray(), marked.Order().ToArray());
    }
}
