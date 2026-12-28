namespace Chevie;

// GOCharacterParameters.ts: graph orbits of the native connected lifts (MIT).
internal static class GOCliffordFamilies
{
    internal static IEnumerable<GOCharacterFamily> Enumerate(GSOCharacterCatalog proper, FamilyIdentity identity)
    {
        using var source = proper.Families.GetEnumerator();
        var index = 0;
        while (source.MoveNext())
        {
            var row = source.Current;
            switch (row.GraphAction)
            {
                case OrthogonalGraphAction.Invariant:
                    yield return new(identity, index++, [row], GOExtension.Positive);
                    yield return new(identity, index++, [row], GOExtension.Negative);
                    break;
                case OrthogonalGraphAction.Multiplier:
                    RequireMarked(row);
                    var twist = NextTwist(source, row);
                    yield return new(identity, index++, [row, twist], GOExtension.Induced);
                    break;
                case OrthogonalGraphAction.Orientation:
                    RequireMarked(row);
                    if (row.Orthogonal.Orientation != SOOrientation.Even) throw Invalid();
                    var evenTwist = NextTwist(source, row);
                    if (!source.MoveNext()) throw Invalid();
                    var other = source.Current;
                    RequireMarked(other);
                    if (other.GraphAction != OrthogonalGraphAction.Orientation || other.Orthogonal.Orientation != SOOrientation.Odd ||
                        !ReferenceEquals(row.Orthogonal.Positive, other.Orthogonal.Positive) ||
                        !ReferenceEquals(row.Orthogonal.Negative, other.Orthogonal.Negative) ||
                        !ReferenceEquals(row.Orbits, other.Orbits)) throw Invalid();
                    var oddTwist = NextTwist(source, other);
                    yield return new(identity, index++, [row, other], GOExtension.Induced);
                    yield return new(identity, index++, [evenTwist, oddTwist], GOExtension.Induced);
                    break;
                default: throw Invalid();
            }
        }
    }

    private static void RequireMarked(GSOCharacterFamily row)
    {
        if (row.Extension != GSOExtension.Marked) throw Invalid();
    }

    private static GSOCharacterFamily NextTwist(IEnumerator<GSOCharacterFamily> source, GSOCharacterFamily row)
    {
        if (!source.MoveNext() || source.Current.Extension != GSOExtension.QuadraticTwist ||
            source.Current.GraphAction != row.GraphAction || !ReferenceEquals(source.Current.Orthogonal, row.Orthogonal))
            throw Invalid();
        return source.Current;
    }

    private static ArithmeticException Invalid() => new("The native GSO stream must retain its ordered graph pairs and multiplier lifts.");
}
