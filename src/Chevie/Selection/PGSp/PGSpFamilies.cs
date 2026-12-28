namespace Chevie;

// selection/ReciprocalDescent.ts and symplectic/{Characters,Classes}.ts (MIT).
internal static class PGSpFamilies
{
    internal sealed record Assignment(int[] Signs, LaurentPolynomial Multiplicity,
        (int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)[] Capacities);

    internal static IEnumerable<PGSpCharacterFamily> Rows(GSpCharacterCatalog cover, FamilyIdentity identity)
    {
        using var reader = cover.Families.GetEnumerator();
        var more = reader.MoveNext();
        var index = 0;
        while (more)
        {
            var first = reader.Current;
            var group = new List<GSpCharacterFamily>();
            do
            {
                group.Add(reader.Current);
                more = reader.MoveNext();
            } while (more && SameProfile(first, reader.Current));
            foreach (var assignment in Assignments(first, cover.QMod4))
            foreach (var lift in group)
            {
                var parity = lift.ScalarOffset.Evaluate(cover.QMod4).Numerator;
                for (var i = 0; i < assignment.Signs.Length; i++)
                    if (assignment.Signs[i] == -1) parity += lift.ScalarWeights[i];
                if (!parity.IsEven) continue;
                for (var solution = 0; solution < (lift.TwistStabilizer == 1 ? 2 : 1); solution++)
                    yield return new(identity, index++, lift, assignment, solution);
            }
        }
    }

    private static bool SameProfile(GSpCharacterFamily a, GSpCharacterFamily b) =>
        a.Orbits.Count == b.Orbits.Count && a.Orbits.Zip(b.Orbits).All(p => Same(p.First, p.Second));

    private static bool Same(ReciprocalOrbit a, ReciprocalOrbit b) =>
        a.Degree == b.Degree && a.Sign == b.Sign && a.Partition.SequenceEqual(b.Partition);

    private static IEnumerable<Assignment> Assignments(GSpCharacterFamily row, int residue)
    {
        var signs = new int[row.Orbits.Count];
        return Visit(0);
        IEnumerable<Assignment> Visit(int index)
        {
            if (index < signs.Length)
            {
                for (var sign = 1; sign >= -1; sign -= 2)
                {
                    if (index > 0 && sign == 1 && signs[index - 1] == -1 && Same(row.Orbits[index], row.Orbits[index - 1])) continue;
                    signs[index] = sign;
                    foreach (var assignment in Visit(index + 1)) yield return assignment;
                }
                yield break;
            }
            var capacities = new List<(int, int, int, int, LaurentPolynomial)>();
            var count = LaurentPolynomial.One;
            foreach (var quadratic in new[] { 1, -1 })
            {
                var primary = row.Orbits.Where((_, i) => signs[i] == quadratic)
                    .Select(o => new SpPrimary(o.Degree, o.Sign, o.Partition.ToArray())).ToArray();
                var supply = new ReciprocalSupply(primary, (d, s) => TraceNegationCounts.ParityPool(d, s, residue, quadratic));
                count *= supply.Multiplicity.Value;
                capacities.AddRange(supply.Capacities.Select(c => (c.Degree, c.Sign, quadratic, c.Required, c.Available)));
            }
            yield return new(signs.ToArray(), count, capacities.ToArray());
        }
    }

    internal static IEnumerable<PGSpClassFamily> Columns(GSpCharacterCatalog cover, FamilyIdentity identity)
    {
        var index = 0;
        foreach (var lift in cover.ClassFamilies)
        {
            var (canonical, selfDualFixed) = PGSpScalarAction.Profile(lift.Class);
            if (!canonical) continue;
            foreach (var order in new[] { 1, 2 })
            {
                var count = TraceNegationCounts.Projective(lift.Class, selfDualFixed, order, cover.QMod4);
                if (!count.IsZero) yield return new(identity, index++, lift, order, selfDualFixed, count);
            }
        }
    }
}
