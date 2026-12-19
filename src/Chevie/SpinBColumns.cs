using System.Numerics;
using static Chevie.SpinBSpringer;

namespace Chevie;

// Clifford cover and class projection follow Lusztig, Character sheaves on disconnected groups, II, §14.1,
// and TsChevie SpinBComponents.ts, CliffordComponents.ts and SpinValues.ts.
// Chevie.jl weylbc.jl, Jean Michel & Goetz Pfeiffer (C) 1994–2012.
// Copyright (c) 2025 Jean Michel and contributors. See PROVENANCE.md for MIT notices.
/// <summary>Rational Spin classes and their source columns for both type B tables.</summary>
internal sealed class SpinBColumns
{
    internal IReadOnlyList<string> Names { get; }
    internal IReadOnlyList<IReadOnlyList<int>> Partitions { get; }
    internal IReadOnlyList<(int Geometric, int Component)> Classes { get; }
    internal IReadOnlyList<LaurentPolynomial> Sizes { get; }
    /// <summary>Base column for each rational class. Both central lifts use the same source.</summary>
    internal int[] Sources { get; }

    /// <summary>Additional local systems for the Green table, in geometric class order.</summary>
    internal Faithful[] Systems { get; }

    /// <summary>Spin(3) uses the simply connected A₁ datum directly. Higher ranks start with SO.</summary>
    internal static BCTableData BaseData(int dimension) =>
        dimension == 3 ? new BCTableData(2) : new BCTableData(dimension, BCFamily.SOOdd);

    /// <summary>Lift the rational columns after the base calculation has supplied their sizes.</summary>
    internal SpinBColumns(BCTableData data)
    {
        var sizes = data.CheckedSizes();
        if (data.Rank == 1)
        {
            Names = data.ColumnNames;
            Classes = data.Classes;
            Partitions = data.ColumnPartitions;
            Sizes = sizes;
            Sources = Enumerable.Range(0, Classes.Count).ToArray();
            Systems = [];
            return;
        }

        var names = new List<string>();
        var classes = new List<(int Geometric, int Component)>();
        var sources = new List<int>();
        var liftedSizes = new List<LaurentPolynomial>();
        var systems = new List<Faithful>();
        for (var i = 0; i < data.Supports.Count; i++)
        {
            var support = data.Supports[i];
            var first = sources.Count;
            void Add(int point, string? name = null, LaurentPolynomial? size = null)
            {
                var source = support.Offset + point;
                classes.Add((i, sources.Count - first));
                sources.Add(source);
                names.Add(name ?? data.ColumnNames[source]);
                liftedSizes.Add(size ?? sizes[source]);
            }

            if (!support.HasDistinctOddParts)
            {
                for (var j = 0; j < support.Order; j++) Add(j);
                continue;
            }

            // The faithful component character has degree √|A_SO| and vanishes
            // off {1,z}. Only the identity point of A_SO has two rational lifts.
            var degree = 1 << (BitOperations.Log2((uint)support.Order) / 2);
            if (degree * degree != support.Order)
                throw new ArithmeticException("The Clifford quotient must have square order.");
            systems.Add(new(support, first, degree));
            var label = PartitionLabels.Name(support.Partition);
            var half = new Rational(1, 2) * sizes[support.Offset];
            Add(0, label + "(1)", half);
            Add(0, label + "(z)", half);
            for (var j = 1; j < support.Order; j++)
            {
                var point = BCLabels.ComponentName(support.Order, j);
                Add(j, $"{label}(lift({point}))");
            }
        }

        Sources = sources.ToArray();
        Systems = systems.ToArray();
        Names = names.AsReadOnly();
        Classes = classes.AsReadOnly();
        Sizes = liftedSizes.AsReadOnly();
        Partitions = Array.AsReadOnly(Sources.Select(j => data.ColumnPartitions[j]).ToArray());
    }
}
