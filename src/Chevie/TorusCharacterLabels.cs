namespace Chevie;

// TsChevie's cyclic charts for GU and Sp use independent identifiers.
// The split GL expression also accepts repeated character names.
internal static class TorusCharacterLabels
{
    internal static IReadOnlyList<string> Copy(IReadOnlyList<string> characters, int count, bool independent)
    {
        if (characters.Count != count)
            throw new ArgumentException("Supply one character name per torus cycle.", nameof(characters));
        var copy = Array.AsReadOnly(characters.ToArray());
        foreach (var name in copy) ArgumentException.ThrowIfNullOrWhiteSpace(name, nameof(characters));
        if (independent) ValidateParameters(copy);
        return copy;
    }

    private static void ValidateParameters(IReadOnlyList<string> characters)
    {
        var names = new HashSet<string>(StringComparer.Ordinal);
        foreach (var name in characters)
        {
            if (!char.IsAsciiLetter(name[0]) || name.Any(c => !char.IsAsciiLetterOrDigit(c) && c != '_'))
                throw new ArgumentException("Invalid torus character identifier.", nameof(characters));
            if (!names.Add(name))
                throw new ArgumentException("Torus character identifiers must be distinct.", nameof(characters));
        }
    }
}
