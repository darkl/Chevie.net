namespace Chevie;

internal static class SelectorPhases
{
    internal static Rational[] Named(IReadOnlyDictionary<string, Rational> eigenvalues, int count,
        Func<int, string> name)
    {
        ArgumentNullException.ThrowIfNull(eigenvalues);
        var named = new Dictionary<string, Rational>(eigenvalues, StringComparer.Ordinal);
        var phases = new Rational[count];
        if (named.Count != phases.Length)
            throw new ArgumentException("Supply one named turn per class orbit.", nameof(eigenvalues));
        for (var i = 0; i < phases.Length; i++)
            if (!named.TryGetValue(name(i), out phases[i]))
                throw new ArgumentException($"Missing class mark {name(i)}.", nameof(eigenvalues));
        return phases;
    }
}
