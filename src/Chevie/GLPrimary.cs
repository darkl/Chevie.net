using System.Text;

namespace Chevie;

/// <summary>Jordan blocks at one named Frobenius orbit of nonzero eigenvalues in GL.</summary>
public sealed class GLPrimary
{
    private readonly int[] parts;

    /// <summary>The case-sensitive name of a representative of the orbit.</summary>
    public string Orbit { get; }

    /// <summary>The declared exact Frobenius period of the representative.</summary>
    public int Degree { get; }

    /// <summary>Jordan block sizes at each eigenvalue in the orbit, in decreasing order.</summary>
    public IReadOnlyList<int> Partition { get; }

    /// <summary>The sum of the block sizes at a single eigenvalue.</summary>
    public int Multiplicity { get; }

    /// <summary>Names an orbit and copies its partition, accepting block sizes in any order.</summary>
    /// <param name="orbit">An identifier starting with a letter or underscore, followed by letters, numbers or underscores.</param>
    /// <param name="degree">The positive length of the orbit.</param>
    /// <param name="partition">One or more positive Jordan block sizes.</param>
    public GLPrimary(string orbit, int degree, params int[] partition)
    {
        ArgumentNullException.ThrowIfNull(orbit);
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        ArgumentNullException.ThrowIfNull(partition);
        ValidateIdentifier(orbit, nameof(orbit));
        if (partition.Length == 0)
            throw new ArgumentException("A primary partition requires at least one block.", nameof(partition));
        parts = partition.OrderDescending().ToArray();
        ArgumentOutOfRangeException.ThrowIfLessThan(parts[^1], 1, nameof(partition));
        Orbit = orbit;
        Degree = degree;
        Partition = Array.AsReadOnly(parts);
        Multiplicity = parts.Sum();
    }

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

    internal string TypeLabel => FormattableString.Invariant($"{Degree}:[{PartitionLabels.Cycles(parts)}]");

    internal static int CompareType(GLPrimary a, GLPrimary b)
    {
        var byDegree = a.Degree.CompareTo(b.Degree);
        if (byDegree != 0) return byDegree;
        var bySize = a.Multiplicity.CompareTo(b.Multiplicity);
        return bySize != 0 ? bySize : a.parts.AsSpan().SequenceCompareTo(b.parts);
    }
}
