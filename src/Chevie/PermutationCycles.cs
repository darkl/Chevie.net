namespace Chevie;

internal static class PermutationCycles
{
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
