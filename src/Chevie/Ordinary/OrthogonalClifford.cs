namespace Chevie;

// The determinant quotient has order two for even O and GO. Each provider
// decides the graph orbit before these common extension choices are applied.
internal readonly struct OrthogonalClifford<T> where T : class
{
    internal IReadOnlyList<T> Restriction { get; }
    // Both public extension enums encode the determinant signs by ±1 and induction by zero.
    internal int Sign { get; }

    private OrthogonalClifford(IReadOnlyList<T> restriction, int sign) =>
        (Restriction, Sign) = (restriction, sign);

    internal static IEnumerable<OrthogonalClifford<T>> Extensions(T invariant)
    {
        var restriction = Array.AsReadOnly(new[] { invariant });
        yield return new(restriction, 1);
        yield return new(restriction, -1);
    }

    internal static OrthogonalClifford<T> Induce(T first, T second) =>
        new(Array.AsReadOnly(new[] { first, second }), 0);

    internal string Label(string connected) => connected + (Sign switch
    {
        1 => " outer 1",
        -1 => " outer -1",
        _ => " outer induced"
    });
}
