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
                    foreach (var extension in OrthogonalClifford<GSOCharacterFamily>.Extensions(row))
                        yield return new(identity, index++, extension);
                    break;
                case OrthogonalGraphAction.Multiplier:
                    RequireMarked(row);
                    var twist = NextTwist(source, row);
                    yield return new(identity, index++, OrthogonalClifford<GSOCharacterFamily>.Induce(row, twist));
                    break;
                case OrthogonalGraphAction.Orientation:
                    RequireMarked(row);
                    var evenTwist = NextTwist(source, row);
                    if (!source.MoveNext()) throw Invalid();
                    var other = source.Current;
                    RequireMarked(other);
                    if (other.GraphAction != OrthogonalGraphAction.Orientation ||
                        !row.Orthogonal.IsFramePairWith(other.Orthogonal)) throw Invalid();
                    var oddTwist = NextTwist(source, other);
                    yield return new(identity, index++, OrthogonalClifford<GSOCharacterFamily>.Induce(row, other));
                    yield return new(identity, index++, OrthogonalClifford<GSOCharacterFamily>.Induce(evenTwist, oddTwist));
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
