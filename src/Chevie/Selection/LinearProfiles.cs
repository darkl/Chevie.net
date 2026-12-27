namespace Chevie;

// GeneralLinearClasses.ts, linearPrimaryProfiles (MIT, see PROVENANCE.md).
internal readonly record struct LinearSlot(int Degree, int[] Partition)
{
    // The ordering of partitions of a fixed size is already lexicographic.
    // Reusing the minimum partition index allows repeated slots exactly once.
    internal static IEnumerable<LinearSlot[]> Profiles(int dimension)
    {
        var partitions = new SymmetricCharacters();
        var prefix = new List<LinearSlot>();
        return Visit(dimension, 1, 1, 0);

        IEnumerable<LinearSlot[]> Visit(int remaining, int firstDegree, int firstSize, int firstIndex)
        {
            if (remaining == 0)
            {
                yield return prefix.ToArray();
                yield break;
            }
            for (var d = firstDegree; d <= remaining; d++)
            {
                for (var size = d == firstDegree ? firstSize : 1; size <= remaining / d; size++)
                {
                    var shapes = partitions.Partitions(size);
                    var start = d == firstDegree && size == firstSize ? firstIndex : 0;
                    for (var i = start; i < shapes.Length; i++)
                    {
                        prefix.Add(new(d, shapes[i]));
                        foreach (var slots in Visit(remaining - d * size, d, size, i))
                            yield return slots;
                        prefix.RemoveAt(prefix.Count - 1);
                    }
                }
            }
        }
    }
}
