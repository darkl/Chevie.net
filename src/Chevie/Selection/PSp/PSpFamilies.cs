namespace Chevie;

// selection/symplectic/{Characters,Classes}.ts (MIT, PROVENANCE.md).
internal static class PSpFamilies
{
    internal static IEnumerable<PSpCharacterFamily> Rows(int rank, int residue, FamilyIdentity identity)
    {
        using var reader = ReciprocalSymbols.Profiles(rank, symplectic: true).GetEnumerator();
        var more = reader.MoveNext();
        var index = 0;
        while (more)
        {
            var first = reader.Current;
            var group = new List<ReciprocalRow>();
            do
            {
                group.Add(reader.Current);
                more = reader.MoveNext();
            } while (more && ReferenceEquals(first.Profile, reader.Current.Profile));
            foreach (var assignment in ReciprocalDescent.Assignments(first.Profile.Orbits, residue))
            foreach (var row in group)
            {
                var weights = row.Profile.Orbits.Select(o => o.Partition.Sum()).ToArray();
                if (ReciprocalDescent.CenterTrivial(ReciprocalDescent.ScalarOffset(row.Negative),
                    weights, assignment.Signs, residue))
                    yield return new(identity, index++, rank, row, assignment);
            }
        }
    }

    internal static IEnumerable<PSpClassFamily> Columns(int rank, int residue, FamilyIdentity identity)
    {
        var index = 0;
        foreach (var family in ReciprocalBlocks.Columns(rank, symplectic: true, static (_, label) => label))
        {
            var lift = family.SymplecticClass;
            var (canonical, fixedLabels) = SymplecticScalarAction.Profile(lift);
            if (!canonical) continue;
            foreach (var order in new[] { 1, 2 })
            {
                var count = TraceNegationCounts.Projective(lift, fixedLabels, order, residue);
                if (!count.IsZero) yield return new(identity, index++, lift, order, fixedLabels, count);
            }
        }
    }
}
