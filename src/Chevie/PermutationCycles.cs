namespace Chevie;

internal static class PermutationCycles
{
    // Compute a nonnegative power in one pass over the cycles.
    internal static int[] Power(int[] map, int exponent)
    {
        var result = new int[map.Length];
        foreach (var cycle in Of(map))
            for (var i = 0; i < cycle.Length; i++)
                result[cycle[i]] = cycle[(i + (long)exponent) % cycle.Length];
        return result;
    }

    // The input is a validated zero-based permutation. Start each cycle at its
    // least index and preserve successor order within it. Both the torus argument
    // positions and the compressed dual slots depend on this convention.
    internal static IEnumerable<int[]> Of(int[] map)
    {
        var seen = new bool[map.Length];
        for (var i = 0; i < map.Length; i++)
        {
            if (seen[i]) continue;
            var cycle = new List<int>();
            for (var j = i; !seen[j]; j = map[j])
            {
                seen[j] = true;
                cycle.Add(j);
            }
            yield return cycle.ToArray();
        }
    }
}
