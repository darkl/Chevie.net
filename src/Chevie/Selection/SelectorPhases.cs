using System.Collections.ObjectModel;

namespace Chevie;

internal static class SelectorPhases
{
    internal static Rational[] Named(IReadOnlyDictionary<string, Rational> eigenvalues, int count,
        Func<int, string> name) => Read(Copy(eigenvalues), count, name);

    // Representatives retain the same ordinal snapshot used to validate their names.
    internal static (IReadOnlyDictionary<string, Rational> Named, Rational[] Phases) Snapshot(
        IReadOnlyDictionary<string, Rational> eigenvalues, int count, Func<int, string> name)
    {
        var copy = Copy(eigenvalues);
        var phases = Read(copy, count, name);
        return (new ReadOnlyDictionary<string, Rational>(copy), phases);
    }

    private static Dictionary<string, Rational> Copy(IReadOnlyDictionary<string, Rational> eigenvalues)
    {
        ArgumentNullException.ThrowIfNull(eigenvalues);
        return new(eigenvalues, StringComparer.Ordinal);
    }

    private static Rational[] Read(Dictionary<string, Rational> eigenvalues, int count, Func<int, string> name)
    {
        var phases = new Rational[count];
        if (eigenvalues.Count != phases.Length)
            throw new ArgumentException("Supply one named turn per class orbit.", nameof(eigenvalues));
        for (var i = 0; i < phases.Length; i++)
            if (!eigenvalues.TryGetValue(name(i), out phases[i]))
                throw new ArgumentException($"Missing class mark {name(i)}.", nameof(eigenvalues));
        return phases;
    }
}
