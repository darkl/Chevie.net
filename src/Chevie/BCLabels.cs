using System.Numerics;
using static Chevie.BCSpringer;

namespace Chevie;

// Row and rational class conventions follow TsChevie's ClassicalFamily.ts
// and ClassicalBCData.ts (MIT, see PROVENANCE.md).
internal static class BCLabels
{
    internal static IReadOnlyList<int> Freeze(int[] parts) => Array.AsReadOnly(parts);

    /// <summary>Higher ranks label rows by signed cycles or symbols, leaving one empty partition per row.</summary>
    internal static IReadOnlyList<IReadOnlyList<int>> EmptyPartitions(int count) =>
        Array.AsReadOnly(Enumerable.Repeat(Freeze([]), count).ToArray());

    /// <summary>Type A₁ labels with an optional cuspidal row for Sp(2) and SO⁻(4) in odd characteristic.</summary>
    internal static (IReadOnlyList<string> Names, IReadOnlyList<IReadOnlyList<int>> Partitions)
        RankOne(bool includeCuspidal)
    {
        string[] names = includeCuspidal ? ["11", "2", "cuspidal"] : ["11", "2"];
        var partitions = new List<IReadOnlyList<int>> { Freeze([1, 1]), Freeze([2]) };
        if (includeCuspidal) partitions.Add(Freeze([]));
        return (Array.AsReadOnly(names), partitions.AsReadOnly());
    }

    /// <summary>Expand supports in the same component order used for the Green and character matrices.</summary>
    internal static IReadOnlyList<string> RationalClassNames(Support[] supports,
        IReadOnlyList<(int Geometric, int Component)> classes, bool characteristicTwo)
    {
        var names = supports.Select(s =>
            (characteristicTwo ? MarkedName(s) : PartitionLabels.Name(s.Partition)) + s.Suffix).ToArray();
        return Array.AsReadOnly(classes.Select(c =>
            ClassName(names[c.Geometric], supports[c.Geometric].Order, c.Component)).ToArray());
    }

    // Parentheses around a block mark epsilon zero. A suffix after the
    // entire partition instead records a component class.
    private static string MarkedName(Support support) =>
        string.Concat(support.Partition.GroupBy(x => x).Select(block =>
        {
            var parts = block.ToArray();
            var label = block.Key >= 10 ? "[" + PartitionLabels.Cycles(parts) + "]" : PartitionLabels.Compact(parts);
            return support.EpsilonZeroParts.Contains(block.Key) ? "(" + label + ")" : label;
        }));

    internal static string ClassName(string name, int order, int component)
    {
        return order == 1 ? name : name + "(" + ComponentName(order, component) + ")";
    }

    internal static string ComponentName(int order, int component)
    {
        var bits = BitOperations.Log2((uint)order);
        var labels = Enumerable.Range(0, bits).Reverse().Select(i => ((component >> i) & 1) == 0 ? "11" : "2");
        return string.Join(",", labels);
    }

    internal static string GreenRowName(char type, int rank, Bipartition cycles) =>
        FormattableString.Invariant($"{type}{rank}:{PartitionLabels.Cycles(cycles.Positive)}|{PartitionLabels.Cycles(cycles.Negative)}");
}
