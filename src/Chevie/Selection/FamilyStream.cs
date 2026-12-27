using System.Globalization;
using System.Numerics;

namespace Chevie;

// Cache one prefix per independent sequence. GL and GU share a sequence
// between sides, while determinant rows and columns have different marks.
internal sealed class FamilyStream<TEntry>(IEnumerable<TEntry> source)
{
    private readonly List<TEntry> entries = [];
    private readonly IEnumerator<TEntry> stream = source.GetEnumerator();

    private void Advance(int index)
    {
        while (entries.Count <= index && stream.MoveNext()) entries.Add(stream.Current);
    }

    internal IEnumerable<TEntry> Replay()
    {
        for (var i = 0; ; i++)
        {
            TEntry entry;
            lock (entries)
            {
                Advance(i);
                if (i >= entries.Count) yield break;
                entry = entries[i];
            }
            yield return entry;
        }
    }

    internal OrdinaryPage<T> Page<T>(int offset, int limit, Func<TEntry, T> select)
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

    internal TEntry Lookup(string id, string prefix, Func<TEntry, string> identifier)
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
                        if (id == identifier(entry)) return entry;
                    }
                }
            }
        }
        throw new ArgumentException("Unknown family for this group, dimension or catalog side.", nameof(id));
    }
}

internal static class FamilyCount
{
    internal static BigInteger Evaluate(BigInteger fieldSize, LaurentPolynomial multiplicity,
        IEnumerable<(int Required, LaurentPolynomial Available)> capacities)
    {
        foreach (var capacity in capacities)
        {
            var supply = capacity.Available.Evaluate(fieldSize);
            if (!supply.IsInteger) throw new InvalidOperationException("Expected an integral orbit supply.");
            if (supply.Numerator < capacity.Required) return BigInteger.Zero;
        }
        var count = multiplicity.Evaluate(fieldSize);
        if (!count.IsInteger || count.Numerator.Sign < 0)
            throw new InvalidOperationException("Expected a nonnegative integral family size.");
        return count.Numerator;
    }
}
