namespace Chevie;

// EvenOrthogonalJordanLabels.ts: the common determinant compensation on occupied spaces (MIT).
internal static class OrthogonalConnectedTuples
{
    // A fused pair contributes both frames in order. Without fixed spaces
    // there is only the empty tuple, even when two frames are identified.
    internal static IEnumerable<IReadOnlyList<string>> Fused(SOEvenBlock? positive, SOEvenBlock? negative)
    {
        foreach (var tuple in Read(positive, negative, SOOrientation.Even)) yield return tuple;
        if (positive != null || negative != null)
            foreach (var tuple in Read(positive, negative, SOOrientation.Odd)) yield return tuple;
    }

    internal static IEnumerable<IReadOnlyList<string>> Read(SOEvenBlock? positive, SOEvenBlock? negative,
        SOOrientation orientation)
    {
        var first = orientation == SOOrientation.Odd && negative == null && positive != null ? 1 : 0;
        var second = orientation == SOOrientation.Odd && negative != null ? 1 : 0;
        yield return Tuple(first, second);
        if (positive != null && negative != null && (positive.Labels.Count == 2 || negative.Labels.Count == 2))
            yield return Tuple(positive.Labels.Count - 1 - first, negative.Labels.Count - 1 - second);
        IReadOnlyList<string> Tuple(int a, int b) => Array.AsReadOnly(new[] { positive?.Labels[a], negative?.Labels[b] }
            .OfType<string>().ToArray());
    }
}
