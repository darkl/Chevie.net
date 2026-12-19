namespace Chevie;

/// <summary>Jordan blocks at one named Frobenius orbit of nonzero eigenvalues in GL.</summary>
public sealed class GLPrimary
{
    private readonly int[] parts;

    /// <summary>The case-sensitive name of a representative of the orbit.</summary>
    public string Orbit { get; }

    /// <summary>The declared exact Frobenius period of the representative.</summary>
    public int Degree { get; }

    /// <summary>Jordan block sizes at each eigenvalue in the orbit, in nonincreasing order.</summary>
    public IReadOnlyList<int> Partition { get; }

    /// <summary>The sum of the block sizes at a single eigenvalue.</summary>
    public int Multiplicity { get; }

    /// <summary>Names an orbit and copies its partition, accepting block sizes in any order.</summary>
    /// <param name="orbit">An identifier starting with a letter or underscore, followed by letters, numbers or underscores.</param>
    /// <param name="degree">The positive length of the orbit.</param>
    /// <param name="partition">One or more positive Jordan block sizes.</param>
    /// <exception cref="ArgumentNullException">The orbit name or partition is null.</exception>
    /// <exception cref="ArgumentException">The identifier is invalid or the partition is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The degree or any part is nonpositive.</exception>
    public GLPrimary(string orbit, int degree, params int[] partition)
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

    internal static int CompareType(GLPrimary a, GLPrimary b)
    {
        var byDegree = a.Degree.CompareTo(b.Degree);
        if (byDegree != 0) return byDegree;
        var bySize = a.Multiplicity.CompareTo(b.Multiplicity);
        return bySize != 0 ? bySize : a.parts.AsSpan().SequenceCompareTo(b.parts);
    }
}
