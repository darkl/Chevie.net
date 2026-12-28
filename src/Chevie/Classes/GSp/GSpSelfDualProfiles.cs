namespace Chevie;

// SymplecticSelfDualProfiles.ts and SymplecticBlockClasses.ts (MIT, PROVENANCE.md).
internal sealed record GSpSelfDualSelection(GSpSelfDualBlock[] Blocks,
    IReadOnlyList<IReadOnlyList<string>> Orbit, int Rank);

internal static class GSpSelfDualProfiles
{
    internal static GSpSelfDualSelection Normalize(GSpSelfDualBlock[] blocks, int rank, MultiplierSquareClass branch)
    {
        var sorted = blocks.OrderBy(b => b.Root).ToArray();
        long used = 0;
        var seen = new HashSet<GSpRoot>();
        foreach (var block in sorted)
        {
            if (!seen.Add(block.Root) || (branch == MultiplierSquareClass.Square) == (block.Root == GSpRoot.Exchanged))
                throw new ArgumentException("Distinct self-dual roots must match the multiplier square class.", nameof(blocks));
            used += (long)block.Rank * block.ReturnDegree;
        }
        if (used > rank) throw new ArgumentException("The self-dual spaces exceed the defining rank.", nameof(blocks));
        if (sorted.Length == 0) return new([], [], 0);
        var partner = sorted.Select(b => b.Partner).ToArray();
        var compare = Compare(sorted, partner);
        var orbit = new List<IReadOnlyList<string>> { Names(compare <= 0 ? sorted : partner) };
        if (compare != 0) orbit.Add(Names(compare <= 0 ? partner : sorted));
        return new(compare <= 0 ? sorted : partner, orbit.AsReadOnly(), (int)used);

        static IReadOnlyList<string> Names(GSpSelfDualBlock[] tuple) =>
            Array.AsReadOnly(tuple.Select(b => b.UnipotentLabel).ToArray());
    }

    private static int Compare(GSpSelfDualBlock[] first, GSpSelfDualBlock[] second)
    {
        for (var i = 0; i < first.Length; i++)
        {
            var comparison = StringComparer.Ordinal.Compare(first[i].UnipotentLabel, second[i].UnipotentLabel);
            if (comparison != 0) return comparison;
        }
        return 0;
    }

    internal static IEnumerable<GSpSelfDualSelection> Enumerate(int rank, MultiplierSquareClass branch)
    {
        var choices = new Dictionary<int, IReadOnlyList<SpSelfDualBlock>>();
        IEnumerable<GSpSelfDualBlock?> Rooted(GSpRoot root, int r)
        {
            if (r == 0) return [null];
            if (!choices.TryGetValue(r, out var columns))
                choices[r] = columns = SpSelfDualBlock.Choices(r);
            return columns.Select(c => new GSpSelfDualBlock(root, c));
        }
        if (branch == MultiplierSquareClass.Nonsquare)
        {
            for (var r = 0; r <= rank / 2; r++)
            foreach (var block in Rooted(GSpRoot.Exchanged, r))
                yield return Normalize(block == null ? [] : [block], rank, branch);
            yield break;
        }
        for (var plus = 0; plus <= rank; plus++)
        for (var minus = 0; minus <= rank - plus; minus++)
        foreach (var a in Rooted(GSpRoot.Plus, plus))
        foreach (var b in Rooted(GSpRoot.Minus, minus))
        {
            var blocks = new[] { a, b }.OfType<GSpSelfDualBlock>().ToArray();
            var selection = Normalize(blocks, rank, branch);
            if (Compare(blocks, selection.Blocks) == 0) yield return selection;
        }
    }
}
