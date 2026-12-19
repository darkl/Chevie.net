using System.Globalization;

namespace Chevie;

// Display conventions follow TsChevie's PartitionNames.ts (MIT, see PROVENANCE.md).
internal static class PartitionLabels
{
    private static IEnumerable<string> Parts(int[] parts) =>
        parts.Select(i => i.ToString(CultureInfo.InvariantCulture));

    // Split type A and unitary torus labels concatenate even multi-digit parts.
    internal static string Compact(int[] parts) => string.Concat(Parts(parts));

    internal static string Cycles(int[] parts) => string.Join(",", Parts(parts));

    // Partitions are decreasing. An empty bipartition component has an empty label.
    internal static string Name(int[] parts) =>
        parts is [>= 10, ..] ? "(" + Cycles(parts) + ")" : Compact(parts);
}
