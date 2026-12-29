namespace Chevie;

// ProjectiveTraceCounts.ts and ScalarOrbitCounts.ts (MIT, PROVENANCE.md).
internal static class TraceNegationCounts
{
    internal static LaurentPolynomial FixedPool(int degree, int sign, MultiplierSquareClass branch, int residue)
    {
        if (degree == 1)
        {
            var square = residue == 1;
            if (branch == MultiplierSquareClass.Nonsquare) square = !square;
            return (sign == 1) == square ? LaurentPolynomial.One : LaurentPolynomial.Zero;
        }
        if (degree % 2 != 0 || sign == -1) return LaurentPolynomial.Zero;
        var half = degree / 2;
        var sum = LaurentPolynomial.Zero;
        for (var r = 1; r <= half; r += 2)
            if (half % r == 0) sum += TypeAJordanData.Mobius(r) * (LaurentPolynomial.Variable.Pow(half / r) - 1);
        if (degree == 2 && branch == MultiplierSquareClass.Nonsquare) sum -= degree;
        return sum * new Rational(1, degree);
    }

    internal static LaurentPolynomial ParityPool(int degree, int sign, int residue, int quadratic) =>
        (ReciprocalCounts.OrbitCount(degree, sign, MultiplierSquareClass.Square) -
            quadratic * FixedPool(degree, sign, MultiplierSquareClass.Square, residue)) * new Rational(1, 2);

    internal static LaurentPolynomial Projective(GSpJordanClass lift, bool selfDualFixed, int scalarOrder, int residue) =>
        Projective(lift.Primary.Select(p => p.Block), lift.ClassMultiplicity, lift.Catalog.OrbitCount,
            lift.Catalog.MultiplierSquareClass, selfDualFixed, scalarOrder, residue);

    internal static LaurentPolynomial Projective(SpJordanClass lift, bool selfDualFixed, int scalarOrder, int residue) =>
        Projective(lift.Primary.Select(p => p.Block), lift.ClassMultiplicity, ReciprocalFamilySelector.OrbitCount,
            MultiplierSquareClass.Square, selfDualFixed, scalarOrder, residue);

    internal static LaurentPolynomial Projective(IEnumerable<SpPrimary> primary, LaurentPolynomial total,
        Func<int, int, LaurentPolynomial> orbitCount, MultiplierSquareClass branch,
        bool selfDualFixed, int scalarOrder, int residue)
    {
        if (!selfDualFixed) return scalarOrder == 1 ? total : LaurentPolynomial.Zero;
        var fixedCount = FixedAssignments(primary, orbitCount, branch, residue);
        return scalarOrder == 2 ? fixedCount : PairedOrbits(total, fixedCount);
    }

    // For a fixed rational label, both stabilizer strata use the same
    // decorated fixed-point polynomial. Compute it once per lift.
    internal static IEnumerable<(int Order, LaurentPolynomial Count)> IsometryOrbits(
        ReciprocalProfile profile, bool selfDualFixed, int residue)
    {
        var total = profile.Supply.Multiplicity.Value;
        if (!selfDualFixed)
        {
            if (!total.IsZero) yield return (1, total);
            yield break;
        }
        var fixedCount = FixedAssignments(profile.Primary, ReciprocalFamilySelector.OrbitCount,
            MultiplierSquareClass.Square, residue);
        var paired = PairedOrbits(total, fixedCount);
        if (!paired.IsZero) yield return (1, paired);
        if (!fixedCount.IsZero) yield return (2, fixedCount);
    }

    private static LaurentPolynomial PairedOrbits(LaurentPolynomial total, LaurentPolynomial fixedCount) =>
        (total - fixedCount) * new Rational(1, 2);

    private static LaurentPolynomial FixedAssignments(IEnumerable<SpPrimary> primary,
        Func<int, int, LaurentPolynomial> orbitCount, MultiplierSquareClass branch, int residue)
    {
        var fixedCount = LaurentPolynomial.One;
        foreach (var pool in primary.GroupBy(p => (p.Degree, p.Sign)))
        {
            var available = orbitCount(pool.Key.Degree, pool.Key.Sign);
            var fixedPool = FixedPool(pool.Key.Degree, pool.Key.Sign, branch, residue);
            var pairedPool = (available - fixedPool) * new Rational(1, 2);
            var colours = pool.GroupBy(p => string.Join(',', p.Partition)).Select(g => new Colour(g.Count())).ToArray();
            fixedCount *= Invariant(colours, fixedPool, pairedPool);
        }
        return fixedCount;
    }

    private sealed record Colour(int Required);

    // For cycles of lengths one and two, allocate each complete negation pair
    // to one partition colour. Both pools use the shared distinct-assignment
    // arithmetic, so different partitions compete for the same irreducibles.
    private static LaurentPolynomial Invariant(Colour[] colours, LaurentPolynomial fixedPool, LaurentPolynomial pairedPool)
    {
        var singles = new List<Colour>();
        var pairs = new List<Colour>();
        var sum = LaurentPolynomial.Zero;
        Visit(0);
        return sum;

        void Visit(int index)
        {
            if (index == colours.Length)
            {
                sum += TypeAJordanData.CountAssignments(singles, fixedPool, ReferenceEquals) *
                    TypeAJordanData.CountAssignments(pairs, pairedPool, ReferenceEquals);
                return;
            }
            var colour = colours[index];
            var oldSingles = singles.Count;
            var oldPairs = pairs.Count;
            for (var count = 0; 2 * count <= colour.Required; count++)
            {
                singles.AddRange(Enumerable.Repeat(colour, colour.Required - 2 * count));
                pairs.AddRange(Enumerable.Repeat(colour, count));
                Visit(index + 1);
                singles.RemoveRange(oldSingles, singles.Count - oldSingles);
                pairs.RemoveRange(oldPairs, pairs.Count - oldPairs);
            }
        }
    }
}
