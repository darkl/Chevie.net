namespace Chevie;

/// <summary>A fixed character power independent of the free integer exponents.</summary>
/// <param name="Argument">Formal class argument.</param>
/// <param name="Exponent">Exact polynomial exponent in q.</param>
public readonly record struct GSpCharacterPower(CharacterArgument Argument, LaurentPolynomial Exponent);

/// <summary>One exact GSp ordinary character coefficient with determinant, multiplier and fixed powers.</summary>
public sealed class GSpCharacterTerm
{
    /// <summary>Exact polynomial coefficient in the selected field branch.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>Arguments in free determinant order. GSp includes the multiplier last; characteristic-two quotient selectors omit it.</summary>
    public IReadOnlyList<CharacterArgument> Arguments { get; }
    /// <summary>Fixed quadratic and scalar-root powers, retained separately from the free marks.</summary>
    public IReadOnlyList<GSpCharacterPower> Powers { get; }
    internal GSpCharacterTerm(LaurentPolynomial coefficient, CharacterArgument[] arguments, GSpCharacterPower[] powers) =>
        (Coefficient, Arguments, Powers) = (coefficient, Array.AsReadOnly(arguments), Array.AsReadOnly(powers));
}

internal sealed class GSpTermCollector(int budget, bool sort)
{
    private sealed class Entry(CharacterArgument[] arguments, GSpCharacterPower[] powers)
    {
        internal LaurentPolynomial Coefficient = LaurentPolynomial.Zero;
        internal T Create<T>(Func<LaurentPolynomial, CharacterArgument[], GSpCharacterPower[], T> create) =>
            create(Coefficient, arguments, powers);
    }
    private readonly Dictionary<string, Entry> entries = new(StringComparer.Ordinal);
    internal void Add(LaurentPolynomial coefficient, CharacterArgument[] arguments, GSpCharacterPower[] powers, string? nativeKey = null)
    {
        if (coefficient.IsZero) return;
        var key = nativeKey ?? (string.Join('|', arguments.Select(a => a.Key)) + (powers.Length == 0 ? "" : GSpArguments.PhaseKey(powers)));
        if (!entries.TryGetValue(key, out var entry))
        {
            if (entries.Count >= budget) throw new InvalidOperationException("The collected GSp expression exceeds maximumTerms.");
            entries[key] = entry = new(arguments, powers);
        }
        entry.Coefficient += coefficient;
    }
    internal IReadOnlyList<GSpCharacterTerm> Terms() => Terms(static (c, a, p) => new GSpCharacterTerm(c, a, p));

    internal IReadOnlyList<T> Terms<T>(Func<string, LaurentPolynomial, CharacterArgument[], GSpCharacterPower[], T> create)
    {
        var ordered = sort ? entries.OrderBy(p => p.Key, CharacterArguments.NativeOrder) : entries.AsEnumerable();
        return Array.AsReadOnly(ordered.Where(p => !p.Value.Coefficient.IsZero)
            .Select(p => p.Value.Create((c, a, powers) => create(p.Key, c, a, powers))).ToArray());
    }

    internal IReadOnlyList<T> Terms<T>(Func<LaurentPolynomial, CharacterArgument[], GSpCharacterPower[], T> create)
    {
        var ordered = sort ? entries.OrderBy(p => p.Key, CharacterArguments.NativeOrder).Select(p => p.Value) : entries.Values.AsEnumerable();
        return Array.AsReadOnly(ordered.Where(e => !e.Coefficient.IsZero).Select(e => e.Create(create)).ToArray());
    }
}
