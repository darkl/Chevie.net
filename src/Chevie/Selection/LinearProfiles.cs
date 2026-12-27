namespace Chevie;

internal readonly record struct LinearSlot(int Degree, int[] Partition)
{
    internal static IEnumerable<LinearSlot[]> Profiles(int dimension) =>
        PrimaryProfiles.Enumerate(dimension, signed: false, static (d, _, p) => new LinearSlot(d, p));
}

// GeneralLinearClasses.ts and PrimaryProfiles.ts (MIT, see PROVENANCE.md).
// Visit nondecreasing multisets in degree, split before nonsplit, size
// and partition order. Repeated decorations use the same minimum index.
internal static class PrimaryProfiles
{
    internal static IEnumerable<T[]> Enumerate<T>(int rank, bool signed, Func<int, int, int[], T> make)
    {
        var partitions = new SymmetricCharacters();
        var prefix = new List<T>();
        return Visit(rank, 1, 1, 1, 0);

        IEnumerable<T[]> Visit(int remaining, int firstDegree, int firstSign, int firstSize, int firstIndex)
        {
            if (remaining == 0)
            {
                yield return prefix.ToArray();
                yield break;
            }
            for (var d = firstDegree; d <= remaining; d++)
            for (var sign = d == firstDegree ? firstSign : 1; sign >= (signed ? -1 : 1); sign -= 2)
            {
                var samePool = d == firstDegree && sign == firstSign;
                for (var size = samePool ? firstSize : 1; size <= remaining / d; size++)
                {
                    var shapes = partitions.Partitions(size);
                    var start = samePool && size == firstSize ? firstIndex : 0;
                    for (var i = start; i < shapes.Length; i++)
                    {
                        prefix.Add(make(d, sign, shapes[i]));
                        foreach (var slots in Visit(remaining - d * size, d, sign, size, i))
                            yield return slots;
                        prefix.RemoveAt(prefix.Count - 1);
                    }
                }
            }
        }
    }
}
