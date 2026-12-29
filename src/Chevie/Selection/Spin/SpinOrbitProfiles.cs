namespace Chevie;

// DualOrbits.ts (MIT, see PROVENANCE.md). The outer partition pair varies
// fastest. Choosing the quadratic side comes after ordering the two partitions.
internal static class SpinOrbitProfiles
{
    private readonly record struct Slot(SpinOrbitPool Pool, Bipartition Pair);

    internal static IEnumerable<(int OppositeSize, SpinOrbitCoordinate[] Coordinates)> Enumerate(SpinOrbitCatalog catalog)
    {
        var symmetric = new SymmetricCharacters();
        var signed = new SignedCharacters();
        for (var opposite = catalog.Rank; opposite >= 0; opposite--)
        {
            var rank = catalog.Rank - opposite;
            var pools = Types(rank).ToArray();
            foreach (var slots in Lists(pools, rank, 0))
            foreach (var coordinates in Mark(slots, catalog))
                yield return (opposite, coordinates);
        }

        IEnumerable<Slot[]> Lists(SpinOrbitPool[] pools, int remaining, int start)
        {
            if (remaining == 0)
            {
                yield return [];
                yield break;
            }
            for (var i = start; i < pools.Length; i++)
            {
                var pool = pools[i];
                if (pool.Degree > remaining) yield break;
                var step = pool.Degree * (pool.Exchanged ? 2 : 1);
                for (var size = 1; size <= remaining / step; size++)
                {
                    foreach (var tail in Lists(pools, remaining - size * step, i))
                    {
                        if (pool.Exchanged)
                        {
                            foreach (var p in symmetric.Partitions(size))
                                yield return [new(pool, new(p, p)), .. tail];
                        }
                        else
                        {
                            foreach (var pair in signed.Bipartitions(size))
                                yield return [new(pool, pair), .. tail];
                        }
                    }
                }
            }
        }
    }

    internal static IEnumerable<(int OppositeSize, SpinOrbitCoordinate[] Coordinates)> Refine(
        SpinOrbitFamily source, SpinOrbitCatalog catalog)
    {
        var slots = source.Coordinates.Select(c => new Slot(c.Pool,
            new Bipartition(c.First.ToArray(), c.Second.ToArray()))).ToArray();
        foreach (var coordinates in Mark(slots, catalog)) yield return (source.OppositeSize, coordinates);
    }

    private static IEnumerable<SpinOrbitPool> Types(int rank)
    {
        int[] signs = [1, -1];
        for (var degree = 1; degree <= rank; degree++)
        foreach (var sign in signs)
        {
            yield return new(degree, sign, false, null);
            if (degree <= rank / 2) yield return new(degree, sign, true, null);
        }
    }

    private static IEnumerable<SpinOrbitCoordinate[]> Mark(Slot[] slots, SpinOrbitCatalog catalog)
    {
        var result = new SpinOrbitCoordinate[slots.Length];
        return Visit(0);

        IEnumerable<SpinOrbitCoordinate[]> Visit(int i)
        {
            if (i == slots.Length)
            {
                yield return [.. result];
                yield break;
            }
            var (pool, pair) = slots[i];
            foreach (var choice in Choices(i, pool))
            {
                result[i] = new(choice, pair, i, i > 0 && result[i - 1].Pool == choice, catalog.IsVector);
                foreach (var marked in Visit(i + 1)) yield return marked;
            }
        }

        IEnumerable<SpinOrbitPool> Choices(int i, SpinOrbitPool pool)
        {
            if (!catalog.HasQuadraticMarks) yield return pool;
            else if (pool.RequiredSign(catalog.MinusOneSign) is int sign)
                yield return pool.WithSign(sign);
            else
            {
                // All positive marks precede all negative marks within a return type.
                if (i == 0 || slots[i - 1].Pool != pool || result[i - 1].Pool.QuadraticSign == 1)
                    yield return pool.WithSign(1);
                yield return pool.WithSign(-1);
            }
        }
    }
}
