using System.Text;

namespace Chevie;

// Class and dual labels share identifier and dimension rules. Each caller retains
// its own partition convention and diagnostics.
internal static class GLOrbitLabels
{
    internal static void ValidateIdentifier(string orbit, string parameterName)
    {
        if (orbit.Length == 0) throw new ArgumentException("An orbit requires a name.", parameterName);
        var first = true;
        foreach (var c in orbit.EnumerateRunes())
        {
            if (c.Value != '_' && !Rune.IsLetter(c) && (first || !Rune.IsNumber(c)))
                throw new ArgumentException("Invalid orbit identifier.", parameterName);
            first = false;
        }
    }

    internal static IReadOnlyList<T> Snapshot<T>(IReadOnlyList<T> entries, int dimension,
        Func<T, (string Name, int Degree, int Multiplicity)> describe,
        string parameterName, string duplicateMessage, string dimensionMessage) where T : class
    {
        var copy = entries.ToArray();
        var names = new HashSet<string>(StringComparer.Ordinal);
        long remaining = dimension;
        foreach (var entry in copy)
        {
            ArgumentNullException.ThrowIfNull(entry, parameterName);
            var (name, degree, multiplicity) = describe(entry);
            if (!names.Add(name)) throw new ArgumentException(duplicateMessage, parameterName);
            // Stop on the first excess so even very large invalid products cannot overflow a sum.
            remaining -= (long)degree * multiplicity;
            if (remaining < 0) break;
        }
        if (remaining != 0) throw new ArgumentException(dimensionMessage, parameterName);
        return Array.AsReadOnly(copy);
    }
}
