namespace Chevie;

// selection/ReciprocalDescent.ts and symplectic/{Characters,Classes}.ts (MIT).
internal static class PGSpFamilies
{
    internal static IEnumerable<PGSpCharacterFamily> Rows(GSpCharacterCatalog cover, FamilyIdentity identity)
    {
        var index = 0;
        foreach (var (lift, assignment) in ReciprocalDescent.AssignedLifts(cover.Families, static r => r.Orbits, cover.QMod4))
        {
            if (!ReciprocalDescent.CenterTrivial(lift.ScalarOffset, lift.ScalarWeights, assignment.Signs, cover.QMod4))
                continue;
            for (var solution = 0; solution < (lift.TwistStabilizer == 1 ? 2 : 1); solution++)
                yield return new(identity, index++, lift, assignment, solution);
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
