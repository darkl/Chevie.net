namespace Chevie;

// ClassLabels.ts (MIT, see PROVENANCE.md). Retain the signed Cayley
// determinants even when their partitions have a common orthogonal label.
internal static class SpinProjectionLabels
{
    internal sealed record Label(SpinOrbitFamily Orbits, SpinVectorClass Projection,
        IReadOnlyList<(string Name, bool Negated)> Parameters, int? Reversal);

    internal static IEnumerable<Label> Enumerate(SpinProjectionCatalog catalog)
    {
        var field = catalog.Field;
        var compare = catalog.SpinorNorm == null && catalog.HasRationalVolume;
        var cache = new Dictionary<(int Eigenvalue, int Dimension, int Determinant), SpinFixedPrimary?[]>();
        var symmetric = new SymmetricCharacters();
        for (var rank = catalog.Dimension / 2; rank >= 0; rank--)
        foreach (var orbits in SpinOrbitCatalog.Vector(rank, field.QMod8).Families)
        foreach (var opposite in symmetric.Partitions(orbits.OppositeSize))
        {
            var (free, parameters) = FreeSpectrum(orbits, opposite);
            var negative = free.Aggregate(catalog.SpinorNorm ?? 1, (s, b) => s * b.SpinorContribution);
            var positive = catalog.DeterminantSign * SpinVectorClass.FreeDeterminant(free, field) * negative;
            var remaining = catalog.Dimension - 2 * rank;
            for (var m = 0; m <= remaining; m += 2)
            foreach (var minus in Fixed(-1, m, negative))
            foreach (var plus in Fixed(1, remaining - m, positive))
            {
                var order = CompareFixed(plus, minus);
                if (order == 0) order = orbits.SideComparison;
                if (compare && order < 0) continue;
                var match = compare && order == 0;
                var unique = SpinVectorClass.HasOddChain(plus, minus);
                var improper = match && !unique && orbits.NegationReversals % 2 != 0;
                int? reversal = match && !improper ? orbits.NegationReversals % 4 : null;
                var primary = new[] { plus, minus }.OfType<SpinVectorPrimary>().Concat(free).ToArray();
                yield return Frame(unique ? SOOrientation.Unique : SOOrientation.Even);
                if (!unique && !improper) yield return Frame(SOOrientation.Odd);

                Label Frame(SOOrientation frame) =>
                    new(orbits, new SpinVectorClass(field.QMod8, primary, frame), parameters, reversal);
            }
        }

        SpinFixedPrimary?[] Fixed(int eigenvalue, int dimension, int determinant)
        {
            var key = (eigenvalue, dimension, determinant);
            if (!cache.TryGetValue(key, out var blocks))
                cache[key] = blocks = FixedSpaces(field, eigenvalue, dimension, determinant).ToArray();
            return blocks;
        }
    }

    private static (SpinFreePrimary[] Free, IReadOnlyList<(string, bool)> Parameters) FreeSpectrum(
        SpinOrbitFamily family, int[] opposite)
    {
        var free = new List<SpinFreePrimary>();
        var parameters = new List<(string, bool)>();
        var catalog = family.Catalog;
        if (opposite.Length != 0)
        {
            free.Add(new(1, catalog.MinusOneSign, catalog.TwoSign, opposite));
            parameters.Add(("i", false));
        }
        foreach (var c in family.Coordinates)
        {
            var p = c.Pool;
            var quadratic = p.QuadraticSign!.Value;
            if (p.Exchanged)
            {
                free.Add(new(2 * p.Degree, 1, quadratic, c.First.ToArray()));
                parameters.Add((c.Name, false));
                continue;
            }
            if (c.First.Count > 0)
            {
                free.Add(new(p.Degree, p.Sign, quadratic, c.First.ToArray()));
                parameters.Add((c.Name, false));
            }
            if (c.Second.Count > 0)
            {
                var other = quadratic * p.NegationSign(catalog.MinusOneSign);
                free.Add(new(p.Degree, p.Sign, other, c.Second.ToArray()));
                parameters.Add((c.Name, true));
            }
        }
        return (free.ToArray(), parameters.AsReadOnly());
    }

    private static IEnumerable<SpinFixedPrimary?> FixedSpaces(SpinField field, int eigenvalue, int dimension, int determinant)
    {
        if (dimension == 0)
        {
            if (determinant == 1) yield return null;
            yield break;
        }
        var rank = dimension / 2;
        int? form = dimension % 2 == 0 ? determinant * field.MinusPower(rank) : null;
        var seen = new HashSet<string>();
        foreach (var block in OrthogonalBlockChoice.Enumerate(rank, form))
        {
            if (!seen.Add(PartitionLabels.Cycles(block.Partition))) continue;
            var length = block.Partition.Distinct().Count(n => n % 2 == 1);
            foreach (var signs in Determinants(length, determinant))
                yield return new SpinFixedPrimary(eigenvalue, block.Partition, signs);
        }
    }

    // The final primitive determinant is forced by the prescribed product.
    private static IEnumerable<int[]> Determinants(int length, int product)
    {
        if (length == 0)
        {
            if (product == 1) yield return [];
            yield break;
        }
        if (length == 1)
        {
            yield return [product];
            yield break;
        }
        foreach (var sign in new[] { 1, -1 })
        foreach (var tail in Determinants(length - 1, sign * product))
            yield return [sign, .. tail];
    }

    private static int CompareFixed(SpinFixedPrimary? a, SpinFixedPrimary? b)
    {
        if (a == null) return b == null ? 0 : -1;
        if (b == null) return 1;
        var order = SpinOrbitCoordinate.CompareParts(a.Partition, b.Partition);
        return order != 0 ? order : SpinOrbitCoordinate.CompareParts(a.Signs, b.Signs);
    }
}
