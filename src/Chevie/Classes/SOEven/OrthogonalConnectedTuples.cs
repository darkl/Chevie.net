namespace Chevie;

// EvenOrthogonalJordanLabels.ts: the common determinant compensation on occupied spaces (MIT).
internal static class OrthogonalConnectedTuples
{
    internal static IEnumerable<IReadOnlyList<string>> Read(SOEvenBlock? positive, SOEvenBlock? negative,
        SOOrientation orientation)
    {
        var first = 0; var second = 0;
        if (orientation == SOOrientation.Odd) { if (negative != null) second = 1; else if (positive != null) first = 1; }
        yield return Tuple(first, second);
        if (positive != null && negative != null && (positive.Labels.Count == 2 || negative.Labels.Count == 2))
            yield return Tuple(positive.Labels.Count - 1 - first, negative.Labels.Count - 1 - second);
        IReadOnlyList<string> Tuple(int a, int b) => Array.AsReadOnly(new[] { positive?.Labels[a], negative?.Labels[b] }
            .OfType<string>().ToArray());
    }
}
