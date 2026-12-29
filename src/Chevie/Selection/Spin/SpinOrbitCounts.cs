namespace Chevie;

// TsChevie DualOrbits.ts (MIT, see PROVENANCE.md).
internal static class SpinOrbitCounts
{
    // The return group is Klein four. An odd iterate retains its element
    // and an even iterate sends all four returns to the identity.
    internal static LaurentPolynomial Available(SpinOrbitPool pool, SpinOrbitCatalog catalog)
    {
        var count = LaurentPolynomial.Zero;
        var bias = LaurentPolynomial.Zero;
        var side = pool.Exchanged ? -1 : 1;
        var refine = pool.QuadraticSign.HasValue && pool.RequiredSign(catalog.MinusOneSign) is null;
        foreach (var index in TypeAJordanData.Divisors(pool.Degree))
        {
            var mobius = TypeAJordanData.Mobius(index);
            if (mobius == 0) continue;
            var d = pool.Degree / index;
            var q = LaurentPolynomial.Variable.Pow(d);
            var residue = d % 2 == 0 ? 1 : catalog.QMod8;
            if (index % 2 != 0)
            {
                // Discard the two-point sets y² = μ and y² = −μ before inversion.
                var cover = d % 2 == 0 ? 1 : catalog.CoveringSign;
                var minus = residue % 4 == 1 ? 1 : -1;
                var fixedRoots = cover == side ? 2 : 0;
                var oppositeRoots = cover * minus == pool.Sign * side ? 2 : 0;
                count += mobius * (q - pool.Sign - fixedRoots - oppositeRoots);
                // Remove the quadratic weights of ±1 and ±i in the return torus.
                if (refine && (residue - pool.Sign) % 8 == 0) bias -= 4 * mobius;
            }
            else if (pool.Sign == 1 && !pool.Exchanged)
            {
                count += (4 * mobius) * (q - 2);
                if (refine) bias += mobius * (2 * q - (residue % 4 == 3 ? 10 : 6));
            }
        }
        if (refine) return (count + pool.QuadraticSign!.Value * bias) * new Rational(1, 8L * pool.Degree);
        return count * new Rational(1, 4L * pool.Degree);
    }

    internal static (IReadOnlyList<(SpinOrbitPool Pool, int Required, LaurentPolynomial Available)> Capacities,
        LaurentPolynomial Multiplicity) Count(SpinOrbitCatalog catalog, SpinOrbitCoordinate[] coordinates)
    {
        var capacities = new List<(SpinOrbitPool, int, LaurentPolynomial)>();
        var count = LaurentPolynomial.One;
        for (var i = 0; i < coordinates.Length;)
        {
            var end = i + 1;
            while (end < coordinates.Length && coordinates[end].Increasing) end++;
            var pool = coordinates[i].Pool;
            var available = catalog.Supply(pool);
            capacities.Add((pool, end - i, available));
            // The partitions decorate already ordered starts. A pool of r
            // coordinates therefore contributes binomial(available, r).
            count *= TypeAJordanData.CountAssignments(new ArraySegment<SpinOrbitCoordinate>(coordinates, i, end - i),
                available, static (_, _) => true);
            i = end;
        }
        return (capacities.AsReadOnly(), count);
    }
}
