namespace Chevie;

internal enum BCFamily
{
    SpOdd, SpCharacteristicTwo, GSpOdd,
    SOOdd, SOCharacteristicTwo, SOPlus, SOPlusCharacteristicTwo, SOMinus
}

// Type B/C/D symbols and Jordan inversion follow TsChevie,
// Chevie.jl Symbols.jl, weylbc.jl and weyld.jl. Jean Michel & Goetz Pfeiffer (C) 1994–2012.
// Partition inversion also credits Jean Michel, Frank Luebeck and Goetz Pfeiffer (C) 1994-2001.
// Copyright (c) 2025 Jean Michel and contributors, (c) 2026 Elad Zelingher.
// MIT licenses and file references are listed in PROVENANCE.md.
internal static class BCSpringer
{
    internal sealed record Support(int[] Partition, int[] EpsilonZeroParts, int Dimension, int Order, int Offset, string Suffix = "")
    {
        /// <summary>Whether every odd block size occurs at most once in the sorted Jordan partition.</summary>
        internal bool HasDistinctOddParts
        {
            get
            {
                for (var i = 1; i < Partition.Length; i++)
                    if (Partition[i] % 2 != 0 && Partition[i] == Partition[i - 1]) return false;
                return true;
            }
        }
    }

    internal sealed record LocalSystem(Support Support, int Mask);
    internal sealed record Series(SignedBasis Basis, LocalSystem[] Systems)
    {
        internal int Rank => Basis.Rank;
    }
    private sealed record Symbol(Series Series, int Index, int[] Top, int[] Union, int[] Intersection)
    {
        internal int? Constituent => Series.Basis.Characters[Index].Constituent;
    }

    internal static bool IsCharacteristicTwo(BCFamily family) =>
        family is BCFamily.SpCharacteristicTwo or BCFamily.SOCharacteristicTwo or BCFamily.SOPlusCharacteristicTwo;

    // Type B in odd characteristic uses XSP(2,0) with positive odd defects 2j+1 and cuspidal rank 2j(j+1).
    // Type D uses XSP(rho,0) with even defects 2j and cuspidal rank rho*j².
    // The spacing rho is four in characteristic two and two in odd characteristic.
    // Type C uses XSP(2,1) or XSP(4,2) with signed defects 1, -1, 3, -3, ...
    // and cuspidal rank s*j*(j+1)/2. Here rho is the spacing and s the lower shift.
    internal static (Series[] Series, Support[] Supports) Build(int rank, SignedCharacters weyl,
        BCFamily family)
    {
        var characteristicTwo = IsCharacteristicTwo(family);
        var typeD = family is BCFamily.SOPlus or BCFamily.SOPlusCharacteristicTwo or BCFamily.SOMinus;
        var orthogonal = typeD || family == BCFamily.SOOdd;
        var rho = characteristicTwo ? 4 : 2;
        var s = orthogonal ? 0 : rho / 2;
        var series = new List<Series>();
        var symbols = new List<Symbol>();
        for (var j = 0; ; j++)
        {
            var (cuspidalRank, defect) = family switch
            {
                _ when typeD => (rho * j * j, 2 * j),
                BCFamily.SOOdd => (2 * j * (j + 1), 2 * j + 1),
                _ => (s * j * (j + 1) / 2, j % 2 == 0 ? j + 1 : -j)
            };
            if (cuspidalRank > rank) break;
            var relativeRank = rank - cuspidalRank;
            // GSp has connected center. Only series with trivial action of
            // the Sp center descend, exactly those with even cuspidal rank.
            if (family == BCFamily.GSpOdd && cuspidalRank % 2 != 0) continue;
            // Only the principal series sees the type D graph action.
            var kind = defect != 0 ? SignedBasisKind.Signed
                : family == BCFamily.SOMinus ? SignedBasisKind.TwistedD : SignedBasisKind.SplitD;
            var basis = SignedBasis.Create(relativeRank, weyl.Bipartitions(relativeRank), kind);
            var block = new Series(basis, new LocalSystem[basis.Characters.Length]);
            series.Add(block);
            for (var i = 0; i < basis.Characters.Length; i++)
            {
                var (top, bottom) = basis.Characters[i].Pair.SymbolRows(defect, step: rho, lowerShift: s);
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
            // Intervals beginning below s are fixed. The others encode
            // component characters up to the relations for the given group.
            var active = intervals.Where(interval => interval[0] >= s).ToArray();
            var (partition, marked) = characteristicTwo
                ? CharacteristicTwoPartition(entries, typeD)
                : (JordanPartition(entries, orthogonal), Array.Empty<int>());
            var dimension = FiberDimension(entries, rho, s);
            if (typeD && singles.Length == 0)
            {
                // A periodic symbol gives two geometric supports with trivial component
                // groups. The constituent assigned to + alternates with the half-rank.
                var plus = 1 - (rank / 2 % 2);
                foreach (var symbol in group.OrderByDescending(x => x.Constituent == plus))
                {
                    var suffix = symbol.Constituent == plus ? "+" : "-";
                    var split = new Support(partition, marked, dimension, 1, offset++, suffix);
                    symbol.Series.Systems[symbol.Index] = new(split, 0);
                    supports.Add(split);
                }
                continue;
            }
            var support = new Support(partition, marked, dimension, group.Count(), offset);
            // In types B and D the last interval fixes the common sign of all intervals.
            // With three distinct odd blocks of multiplicity one, CHEVIE uses
            // the product of the two generators followed by the first generator.
            var changeBasis = orthogonal && !characteristicTwo &&
                (support.Order == 4 || typeD && support.Order == 8) &&
                support.HasDistinctOddParts;
            var width = orthogonal ? active.Length - 1 : active.Length;
            var systems = group.ToArray();
            var masks = systems.Select(symbol =>
            {
                bool Flipped(List<int> interval) => interval.Any(x => symbol.Top.Contains(x) != top.Contains(x));
                var invert = orthogonal && Flipped(active[^1]);
                var mask = 0;
                for (var i = 0; i < width; i++)
                    mask = checked(2 * mask + (Flipped(active[i]) != invert ? 1 : 0));
                if (!changeBasis) return mask;
                // Four single odd blocks in D inherit the Spin quotient ordering.
                // CHEVIE indexes characters from the all-ones mask down to zero.
                if (support.Order == 8 && typeD)
                {
                    ReadOnlySpan<int> permutation = [2, 6, 4, 1, 5, 0, 3, 7];
                    return 7 - permutation[7 - mask];
                }
                var first = mask >> 1;
                var second = mask & 1;
                return 2 * (first ^ second) + first;
            }).ToArray();
            if (family == BCFamily.GSpOdd)
                masks = QuotientCharacters(masks, active.Length);
            if (masks.Any(mask => mask >= support.Order) || masks.Distinct().Count() != support.Order)
                throw new ArithmeticException("Invalid component characters.");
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

    private static int FiberDimension(int[] entries, int rho, int s)
    {
        long m = entries.Length / 2;
        var sum = entries.Reverse().Select((x, i) => (long)x * i).Sum();
        // The distinguished symbol has defect zero for D and one for B/C.
        var defect = entries.Length % 2;
        return checked((int)(sum - rho * m * (m - 1) * (4 * m - 5 + 6 * defect) / 6 - s * m * m));
    }

    // Repeated entries encode equal even blocks in types B and D and equal odd blocks in type C.
    private static int[] JordanPartition(int[] entries, bool orthogonal)
    {
        var parts = new List<int>();
        for (var i = 0; i < entries.Length; i++)
        {
            var part = 2 * (entries[i] - i) + (orthogonal ? 1 : 0);
            if (i + 1 < entries.Length && entries[i + 1] == entries[i])
            {
                i++;
                part--;
                if (part == 0) continue;
                parts.Add(part);
                parts.Add(part);
            }
            else if (part != 0) parts.Add(part);
        }
        return parts.OrderDescending().ToArray();
    }

    // In XSP(4,2) and XSP(4,0), adjacent entries at distance one give equal odd
    // blocks. Coincident entries give equal even blocks with epsilon zero.
    // The type D inversion adds two to each block before removing zero parts.
    private static (int[] Partition, int[] Marked) CharacteristicTwoPartition(int[] entries, bool typeD)
    {
        var parts = new List<int>();
        var marked = new List<int>();
        for (var i = 0; i < entries.Length; i++)
        {
            var part = 2 * (entries[i] - 2 * i) + (typeD ? 2 : 0);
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
