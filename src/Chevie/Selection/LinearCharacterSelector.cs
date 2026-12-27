using System.Globalization;
using System.Numerics;

namespace Chevie;

/// <summary>Selects GL or GU primary families and evaluates one symbolic ordinary character at a time.</summary>
/// <typeparam name="TFactor">The group's dual orbit type.</typeparam>
/// <typeparam name="TClass">The group's Jordan class type.</typeparam>
/// <typeparam name="TExpression">The group's ordinary expression with ordered norm arguments.</typeparam>
/// <remarks>
/// Use <see cref="OrdinaryCharacterSelector.GL"/> or <see cref="OrdinaryCharacterSelector.GU"/>.
/// The two sides share a stream of profiles. Paging caches the visited prefix and one lookahead.
/// Only <see cref="Expression"/> expands a selected row and column.
/// </remarks>
public sealed class LinearCharacterSelector<TFactor, TClass, TExpression>
{
    private sealed record Entry(LinearCharacterFamily<TFactor> Row, LinearClassFamily<TClass> Column);
    private readonly List<Entry> entries = [];
    private readonly IEnumerator<Entry> stream;
    private readonly string rowPrefix;
    private readonly string columnPrefix;
    private readonly Func<TClass, IReadOnlyList<TFactor>, int, TExpression> evaluate;
    private readonly int maximumTerms;

    internal LinearCharacterSelector(string kind, int dimension, int maximumTerms,
        Func<LinearSlot[], (TClass Label, TypeAJordanData Data, TFactor[] Factors, TypeADualFactor[] Dual)> bind,
        Func<TClass, IReadOnlyList<TFactor>, int, TExpression> evaluate)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        this.maximumTerms = maximumTerms;
        this.evaluate = evaluate;

        // Field.ts and Selection.ts encode sorted group keys and [series, label] as URI components.
        var group = FormattableString.Invariant($"{{\"dimension\":{dimension},\"kind\":\"{kind}\"}}");
        var key = "ordinary/v1/" + Uri.EscapeDataString(group);
        rowPrefix = key + "/character/";
        columnPrefix = key + "/class/";
        stream = LinearSlot.Profiles(dimension).Select((slots, index) =>
        {
            var (label, data, factors, dual) = bind(slots);
            var suffix = index.ToString(CultureInfo.InvariantCulture) + "/" +
                Uri.EscapeDataString($"[\"{kind}\",\"{data.TypeName}\"]");
            var expansion = new TypeACharacterExpansion(dimension, data, dual);
            return new Entry(new(rowPrefix + suffix, data, factors, expansion),
                new(columnPrefix + suffix, data, label));
        }).GetEnumerator();
    }

    /// <summary>Lists dual profiles, starting at a zero-based offset. The limit must be positive.</summary>
    public OrdinaryPage<LinearCharacterFamily<TFactor>> Characters(int offset = 0, int limit = 32) =>
        Page(offset, limit, entry => entry.Row);

    /// <summary>Lists class profiles, starting at a zero-based offset. The limit must be positive.</summary>
    public OrdinaryPage<LinearClassFamily<TClass>> Classes(int offset = 0, int limit = 32) =>
        Page(offset, limit, entry => entry.Column);

    /// <summary>Forms the exact symbolic character value for a pair of family identifiers.</summary>
    /// <param name="characterId">A row ID from <see cref="Characters"/>.</param>
    /// <param name="classId">A column ID from <see cref="Classes"/>.</param>
    /// <exception cref="ArgumentException">An ID does not belong to this catalog and side.</exception>
    /// <exception cref="InvalidOperationException">The selected expansion exceeds the term budget.</exception>
    public TExpression Expression(string characterId, string classId)
    {
        var row = Lookup(characterId, rowPrefix).Row;
        var column = Lookup(classId, columnPrefix).Column;
        return evaluate(column.Class, row.Factors, maximumTerms);
    }

    /// <summary>Counts the members of a family at a prime power. Zero means insufficient distinct orbits.</summary>
    /// <param name="id">Either a character or a class identifier in this catalog.</param>
    /// <param name="fieldSize">A prime power q between 2 and 2^53 − 1.</param>
    /// <exception cref="ArgumentException">The identifier is invalid.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the supported domain.</exception>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        var entry = Lookup(id, id.StartsWith(rowPrefix, StringComparison.Ordinal) ? rowPrefix : columnPrefix);
        TypeAClassPhases.ValidateFieldSize(fieldSize);
        var count = entry.Row.Multiplicity.Evaluate(fieldSize);
        if (!count.IsInteger || count.Numerator.Sign < 0)
            throw new InvalidOperationException("Expected a nonnegative integral family size.");
        return count.Numerator;
    }

    private void Advance(int index)
    {
        while (entries.Count <= index && stream.MoveNext()) entries.Add(stream.Current);
    }

    private OrdinaryPage<T> Page<T>(int offset, int limit, Func<Entry, T> select)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(offset);
        ArgumentOutOfRangeException.ThrowIfLessThan(limit, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(limit, int.MaxValue - offset);
        var end = offset + limit;
        lock (entries)
        {
            Advance(end);
            var result = new T[Math.Max(0, Math.Min(end, entries.Count) - offset)];
            for (var i = 0; i < result.Length; i++) result[i] = select(entries[offset + i]);
            return new(result, entries.Count > end ? end : null);
        }
    }

    private Entry Lookup(string id, string prefix)
    {
        ArgumentNullException.ThrowIfNull(id);
        if (id.StartsWith(prefix, StringComparison.Ordinal))
        {
            var rest = id.AsSpan(prefix.Length);
            var slash = rest.IndexOf('/');
            if (slash > 0 && int.TryParse(rest[..slash], NumberStyles.None, CultureInfo.InvariantCulture, out var index))
            {
                lock (entries)
                {
                    Advance(index);
                    if (index < entries.Count)
                    {
                        var entry = entries[index];
                        if (id == (prefix == rowPrefix ? entry.Row.Id : entry.Column.Id)) return entry;
                    }
                }
            }
        }
        throw new ArgumentException("Unknown family for this group, dimension or catalog side.", nameof(id));
    }
}
