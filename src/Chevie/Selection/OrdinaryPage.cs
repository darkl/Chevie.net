namespace Chevie;

/// <summary>A read-only slice of an ordered catalog or symbolic term sum.</summary>
/// <typeparam name="T">The family or term type.</typeparam>
public sealed class OrdinaryPage<T>
{
    /// <summary>Items in source order, starting at the requested offset.</summary>
    public IReadOnlyList<T> Items { get; }

    /// <summary>The offset of the following page, or null at the end of the sequence.</summary>
    public int? NextOffset { get; }

    internal OrdinaryPage(T[] items, int? nextOffset) => (Items, NextOffset) = (Array.AsReadOnly(items), nextOffset);
}

// Selection.ts (MIT, see PROVENANCE.md). A family stream supplies one
// lookahead entry. A prepared type A sum already has a known length.
internal readonly struct PageWindow
{
    private readonly int offset;
    internal int End { get; }

    internal PageWindow(int offset, int limit)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(offset);
        ArgumentOutOfRangeException.ThrowIfLessThan(limit, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(limit, int.MaxValue - offset);
        this.offset = offset;
        End = offset + limit;
    }

    internal OrdinaryPage<T> Read<T>(IReadOnlyList<T> source) => Read(source, static x => x);

    internal OrdinaryPage<T> Read<TEntry, T>(IReadOnlyList<TEntry> source, Func<TEntry, T> select)
    {
        var result = new T[Math.Max(0, Math.Min(End, source.Count) - offset)];
        for (var i = 0; i < result.Length; i++) result[i] = select(source[offset + i]);
        return new(result, source.Count > End ? End : null);
    }
}

// Keep one immutable expansion per selector. A failed preparation leaves
// the previous pair intact, and changing the term window reuses the sum.
internal sealed class LastExpression<TKey, TValue> where TKey : struct, IEquatable<TKey>
{
    private readonly Lock gate = new();
    private (TKey Key, TValue Value)? previous;

    internal TValue Get(TKey key, Func<TValue> prepare)
    {
        lock (gate)
        {
            if (previous is { } old && old.Key.Equals(key)) return old.Value;
            var value = prepare();
            previous = (key, value);
            return value;
        }
    }
}
