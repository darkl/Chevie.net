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
/// Only <see cref="Expression"/> and <see cref="Specialize"/> expand a selected row and column.
/// </remarks>
public sealed class LinearCharacterSelector<TFactor, TClass, TExpression>
{
    private sealed record Entry(LinearCharacterFamily<TFactor> Row, LinearClassFamily<TClass> Column);
    private readonly List<Entry> entries = [];
    private readonly IEnumerator<Entry> stream;
    private readonly string rowPrefix;
    private readonly string columnPrefix;
    private readonly Func<TClass, IReadOnlyList<TFactor>, int, TExpression> evaluate;
    internal delegate LinearCharacterValue Specializer(TExpression expression, BigInteger fieldSize,
        IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents);
    private readonly Specializer specialize;
    private readonly int maximumTerms;

    internal LinearCharacterSelector(string kind, int dimension, int maximumTerms,
        Func<LinearSlot[], (TClass Label, TypeAJordanData Data, TFactor[] Factors, TypeADualFactor[] Dual)> bind,
        Func<TClass, IReadOnlyList<TFactor>, int, TExpression> evaluate, Specializer specialize)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        this.maximumTerms = maximumTerms;
        this.evaluate = evaluate;
        this.specialize = specialize;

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

    /// <summary>Evaluates a selected pair at named class phases and ordered dual exponents.</summary>
    /// <param name="characterId">A row ID from <see cref="Characters"/>.</param>
    /// <param name="classId">A column ID from <see cref="Classes"/>.</param>
    /// <param name="fieldSize">A prime power q with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Exactly the selected class names, case sensitive, with rational turns modulo one.</param>
    /// <param name="exponents">Integer exponents in the order of the selected character factors.</param>
    /// <returns>The exact degree, character value and contributions in symbolic order.</returns>
    /// <exception cref="ArgumentException">An ID, mark name, orbit or exponent list is invalid.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the supported domain.</exception>
    /// <exception cref="InvalidOperationException">The selected expansion exceeds the term budget.</exception>
    /// <exception cref="OverflowException">A required cyclotomic conductor exceeds the supported integer range.</exception>
    public LinearCharacterValue Specialize(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(eigenvalues);
        ArgumentNullException.ThrowIfNull(exponents);
        var row = Lookup(characterId, rowPrefix).Row;
        var column = Lookup(classId, columnPrefix).Column;
        var primary = column.Data.Primary;
        var named = new Dictionary<string, Rational>(eigenvalues, StringComparer.Ordinal);
        var phases = new Rational[primary.Count];
        if (named.Count != phases.Length)
            throw new ArgumentException("Supply one named turn per class orbit.", nameof(eigenvalues));
        for (var i = 0; i < phases.Length; i++)
            if (!named.TryGetValue(primary[i].Orbit, out phases[i]))
                throw new ArgumentException($"Missing class mark {primary[i].Orbit}.", nameof(eigenvalues));
        return specialize(evaluate(column.Class, row.Factors, maximumTerms), fieldSize, phases, exponents);
    }

    /// <summary>Counts the members of a family at a prime power. Zero means insufficient distinct orbits.</summary>
    /// <param name="id">Either a character or a class identifier in this catalog.</param>
    /// <param name="fieldSize">A prime power q ≥ 2, with arbitrary-precision size and characteristic.</param>
    /// <exception cref="ArgumentException">The identifier is invalid.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The size is not a prime power of at least two.</exception>
    /// <remarks>Counts use integer and rational arithmetic alone. Large prime characteristics
    /// beyond the deterministic strong-test bound can require expensive trial division.</remarks>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        var entry = Lookup(id, id.StartsWith(rowPrefix, StringComparison.Ordinal) ? rowPrefix : columnPrefix);
        PrimePower.Validate(fieldSize);
        foreach (var capacity in entry.Row.Capacities)
        {
            var supply = capacity.Available.Evaluate(fieldSize);
            if (!supply.IsInteger) throw new InvalidOperationException("Expected an integral orbit supply.");
            if (supply.Numerator < capacity.Required) return BigInteger.Zero;
        }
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
