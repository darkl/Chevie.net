namespace Chevie;

// selection/ReciprocalDescent.ts and symplectic/{Characters,Classes}.ts (MIT).
internal static class PGSpFamilies
{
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
            } while (more && ReciprocalDescent.SameProfile(first.Orbits, reader.Current.Orbits));
            foreach (var assignment in ReciprocalDescent.Assignments(first.Orbits, cover.QMod4))
            foreach (var lift in group)
            {
                if (!ReciprocalDescent.CenterTrivial(lift.ScalarOffset, lift.ScalarWeights, assignment.Signs, cover.QMod4))
                    continue;
                for (var solution = 0; solution < (lift.TwistStabilizer == 1 ? 2 : 1); solution++)
                    yield return new(identity, index++, lift, assignment, solution);
            }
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
