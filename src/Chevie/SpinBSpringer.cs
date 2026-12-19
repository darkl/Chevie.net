using System.Numerics;
using static Chevie.BCSpringer;

namespace Chevie;

// Lusztig, Character sheaves on disconnected groups, II, §§14.1–14.5.
// Adapted from TsChevie SpinBComponents.ts, CliffordComponents.ts and SpinSpringer.ts.
// Chevie.jl weylbc.jl, Jean Michel & Goetz Pfeiffer (C) 1994–2012.
// Copyright (c) 2025 Jean Michel and contributors. See PROVENANCE.md for MIT notices.
internal static class SpinBSpringer
{
    internal sealed record Column(int Geometric, int Component, int Source, string Name, bool HalfSize);
    internal sealed record Faithful(Support Support, int FirstColumn, int Degree);

    /// <summary>Lift the SO component classes and locate the two central columns of each faithful system.</summary>
    internal static (Column[] Columns, Faithful[] Systems) Lift(BCTableData quotient)
    {
        var columns = new List<Column>();
        var systems = new List<Faithful>();
        for (var i = 0; i < quotient.Supports.Count; i++)
        {
            var support = quotient.Supports[i];
            var odd = support.Partition.Where(part => part % 2 != 0).ToArray();
            if (odd.Distinct().Count() != odd.Length)
            {
                for (var j = 0; j < support.Order; j++)
                    columns.Add(new(i, j, support.Offset + j, quotient.ColumnNames[support.Offset + j], false));
                continue;
            }

            // The Clifford quotient has order 2^(k−1) for k distinct odd blocks.
            // Its faithful character has degree 2^((k−1)/2) and vanishes off {1,z}.
            var degree = 1 << (BitOperations.Log2((uint)support.Order) / 2);
            if (degree * degree != support.Order)
                throw new ArithmeticException("The Clifford quotient must have square order.");
            systems.Add(new(support, columns.Count, degree));
            var name = PartitionLabels.Name(support.Partition);
            columns.Add(new(i, 0, support.Offset, name + "(1)", true));
            columns.Add(new(i, 1, support.Offset, name + "(z)", true));
            for (var j = 1; j < support.Order; j++)
            {
                var point = BCLabels.ComponentName(support.Order, j);
                columns.Add(new(i, j + 1, support.Offset + j, $"{name}(lift({point}))", false));
            }
        }
        return (columns.ToArray(), systems.ToArray());
    }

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
