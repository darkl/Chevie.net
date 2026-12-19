using System.Globalization;
using System.Numerics;

namespace Chevie;

// Murnaghan–Nakayama recursion for the Weyl characters used by split type A and signed cycle characters.
// Based on TsChevie's SymmetricCharacters.ts (MIT, see PROVENANCE.md).
internal sealed class SymmetricCharacters
{
    // Each partition is generated once, so its array identity is a stable cache key.
    private readonly Dictionary<int, int[][]> partitions = [];
    private readonly Dictionary<(int[] Shape, int[] Cycles, int Offset), BigInteger> characters = [];

    internal int[][] Partitions(int n)
    {
        if (partitions.TryGetValue(n, out var cached)) return cached;
        var result = new List<int[]>();
        var prefix = new int[n];

        void Visit(int remaining, int largest, int depth)
        {
            if (remaining == 0)
            {
                result.Add(prefix[..depth]);
                return;
            }
            for (var part = 1; part <= Math.Min(remaining, largest); part++)
            {
                prefix[depth] = part;
                Visit(remaining - part, part, depth + 1);
            }
        }

        Visit(n, n, 0);
        return partitions[n] = result.ToArray();
    }

    internal static string PartitionName(int[] parts)
    {
        var digits = parts.Select(i => i.ToString(CultureInfo.InvariantCulture));
        return parts.Length > 0 && parts[0] >= 10 ? "(" + string.Join(",", digits) + ")" : string.Concat(digits);
    }

    internal static BigInteger Centralizer(int[] cycles)
    {
        var result = BigInteger.One;
        var multiplicity = 0;
        for (var i = 0; i < cycles.Length; i++)
        {
            multiplicity = i > 0 && cycles[i] == cycles[i - 1] ? multiplicity + 1 : 1;
            result *= (BigInteger)cycles[i] * multiplicity;
        }
        return result;
    }

    internal BigInteger Character(int[] shape, int[] cycles, int offset = 0)
    {
        if (offset == cycles.Length) return shape.Length == 0 ? BigInteger.One : BigInteger.Zero;
        var key = (shape, cycles, offset);
        if (characters.TryGetValue(key, out var cached)) return cached;

        var result = BigInteger.Zero;
        foreach (var inner in Partitions(shape.Sum() - cycles[offset]))
        {
            var height = RibbonHeight(shape, inner);
            if (height == 0) continue;
            var term = Character(inner, cycles, offset + 1);
            result += height % 2 == 1 ? term : -term;
        }
        return characters[key] = result;
    }

    // A border strip occupies consecutive rows. Adjacent nonempty intervals
    // overlap in exactly one column (connected, with no 2-by-2 square).
    internal static int RibbonHeight(int[] outer, int[] inner)
    {
        if (inner.Length > outer.Length) return 0;
        var height = 0;
        var previousStart = 0;
        var previousRow = -1;
        for (var row = 0; row < outer.Length; row++)
        {
            var start = row < inner.Length ? inner[row] : 0;
            if (start > outer[row]) return 0;
            if (start == outer[row]) continue;
            if (height > 0 && (row != previousRow + 1 || outer[row] != previousStart + 1)) return 0;
            previousRow = row;
            previousStart = start;
            height++;
        }
        return height;
    }
}
