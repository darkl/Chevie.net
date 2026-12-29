namespace Chevie;

// OrthogonalJordanData.ts and selection/orthogonal/Isometries.ts (MIT).
// Distribute rank before imposing the Witt condition or any similitude action.
// With two odd fixed spaces, the caller has already removed the two lines.
internal static class OrthogonalJordanBlocks
{
    internal static IEnumerable<(SpPrimary[] Primary, T Positive, T Negative)> Distribute<T>(
        int remaining, Func<int, IEnumerable<T>> blocks)
    {
        for (var i = 0; i <= remaining; i++)
        foreach (var plus in blocks(i))
        for (var j = 0; j <= remaining - i; j++)
        foreach (var minus in blocks(j))
        foreach (var primary in PrimaryProfiles.Enumerate(remaining - i - j, true, static (d, s, p) => new SpPrimary(d, s, p)))
            yield return (primary, plus, minus);
    }

    internal static int PositiveDiscriminant(int residue, int witt, SpPrimary[] primary, int negative) =>
        (2 - residue) * witt * ReciprocalSupply.ProfileWittSign(primary) * negative;

    internal static SpPrimary[] Sorted(SpPrimary[] primary)
    {
        ArgumentNullException.ThrowIfNull(primary);
        foreach (var p in primary) ArgumentNullException.ThrowIfNull(p, nameof(primary));
        return primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
    }

    internal static long Rank(IEnumerable<SpPrimary> primary) =>
        primary.Aggregate(0L, (sum, p) => checked(sum + (long)p.Degree * p.Multiplicity));
}
