using static Chevie.BCSpringer;

namespace Chevie;

// Lusztig, Character sheaves on disconnected groups, II, §§14.1–14.5.
// Adapted from TsChevie SpinSpringer.ts.
// Chevie.jl weylbc.jl, Jean Michel & Goetz Pfeiffer (C) 1994–2012.
// Copyright (c) 2025 Jean Michel and contributors. See PROVENANCE.md for MIT notices.
internal static class SpinBSpringer
{
    /// <summary>A faithful local system and its degree. FirstColumn indexes 1 and FirstColumn + 1 indexes z.</summary>
    internal sealed record Faithful(Support Support, int FirstColumn, int Degree);

    /// <summary>Order the faithful local systems by Springer series and then by signed Weyl character.</summary>
    internal static IEnumerable<(SignedBasis Basis, Faithful[] Systems)> Series(
        SignedCharacters weyl, Faithful[] systems)
    {
        // The bipartition size is the relative rank. Decreasing size orders the
        // cuspidal ranks 4d²−3d by d = 0, 1, −1, 2, −2, ... with admissible parity.
        var pairs = systems.Select(s => (System: s, Pair: Parameter(s.Support.Partition)));
        var groups = pairs.GroupBy(p => p.Pair.Positive.Sum() + p.Pair.Negative.Sum());
        foreach (var group in groups.OrderByDescending(g => g.Key))
        {
            var labels = weyl.Bipartitions(group.Key);
            var ordered = new Faithful[labels.Length];
            foreach (var (system, pair) in group)
            {
                var index = Array.FindIndex(labels, p => p.Positive.AsSpan().SequenceEqual(pair.Positive)
                    && p.Negative.AsSpan().SequenceEqual(pair.Negative));
                if (index < 0 || ordered[index] is not null)
                    throw new ArithmeticException("Invalid faithful Spin bipartition.");
                ordered[index] = system;
            }
            if (ordered.Any(s => s is null))
                throw new ArithmeticException("Incomplete faithful Spin Springer series.");
            yield return (SignedBasis.Create(group.Key, labels, SignedBasisKind.Signed), ordered);
        }
    }

    // Read the Jordan blocks in increasing order. Each odd block changes
    // the charge, while a pair of equal even blocks contributes to both rows.
    private static Bipartition Parameter(int[] partition)
    {
        var upper = new List<int>();
        var lower = new List<int>();
        var charge = 0;
        for (var i = partition.Length - 1; i >= 0; i--)
        {
            var part = partition[i];
            var residue = part % 4;
            if (residue == 1)
            {
                upper.Add((part - 1) / 4 - charge);
                charge++;
            }
            else if (residue == 3)
            {
                lower.Add((part - 3) / 4 + charge);
                charge--;
            }
            else
            {
                if (--i < 0 || partition[i] != part)
                    throw new ArithmeticException("Even Spin blocks must occur in pairs.");
                upper.Add((part + residue) / 4 - charge);
                lower.Add((part - residue) / 4 + charge);
            }
        }
        var a = upper.Where(x => x != 0).Reverse().ToArray();
        var b = lower.Where(x => x != 0).Reverse().ToArray();
        return charge > 0 ? new(a, b) : new(b, a);
    }
}
