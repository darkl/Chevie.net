namespace Chevie;

// Shared formal orbit and block data. The enclosing class determines the Frobenius action.
internal sealed class TypeAPrimary
{
    private readonly int[] parts;

    internal string Orbit { get; }
    internal int Degree { get; }
    internal IReadOnlyList<int> Partition { get; }
    internal int Multiplicity { get; }

    internal TypeAPrimary(string orbit, int degree, int[] partition)
    {
        ArgumentNullException.ThrowIfNull(orbit);
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        ArgumentNullException.ThrowIfNull(partition);
        GLOrbitLabels.ValidateIdentifier(orbit, nameof(orbit));
        if (partition.Length == 0)
            throw new ArgumentException("A primary partition requires at least one block.", nameof(partition));
        parts = partition.OrderDescending().ToArray();
        ArgumentOutOfRangeException.ThrowIfLessThan(parts[^1], 1, nameof(partition));
        Orbit = orbit;
        Degree = degree;
        Partition = Array.AsReadOnly(parts);
        Multiplicity = parts.Sum();
    }

    internal string TypeLabel => FormattableString.Invariant($"{Degree}:[{PartitionLabels.Cycles(parts)}]");

    internal static int CompareType(TypeAPrimary a, TypeAPrimary b)
    {
        var byDegree = a.Degree.CompareTo(b.Degree);
        if (byDegree != 0) return byDegree;
        var bySize = a.Multiplicity.CompareTo(b.Multiplicity);
        return bySize != 0 ? bySize : a.parts.AsSpan().SequenceCompareTo(b.parts);
    }
}
