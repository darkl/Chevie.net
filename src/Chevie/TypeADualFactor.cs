namespace Chevie;

// Dual row partitions must already be ordered, unlike the block sizes of a Jordan class.
internal sealed class TypeADualFactor
{
    internal string Character { get; }
    internal int Degree { get; }
    internal IReadOnlyList<int> Partition { get; }
    internal int Multiplicity { get; }

    internal TypeADualFactor(string character, int degree, int[] partition)
    {
        ArgumentNullException.ThrowIfNull(character);
        GLOrbitLabels.ValidateIdentifier(character, nameof(character));
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        ArgumentNullException.ThrowIfNull(partition);
        if (partition.Length == 0) throw new ArgumentException("A dual partition cannot be empty.", nameof(partition));
        var parts = partition.ToArray();
        for (var i = 0; i < parts.Length; i++)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(parts[i], 1, nameof(partition));
            if (i > 0 && parts[i] > parts[i - 1])
                throw new ArgumentException("Supply the dual partition in nonincreasing order.", nameof(partition));
        }
        Character = character;
        Degree = degree;
        Partition = Array.AsReadOnly(parts);
        Multiplicity = parts.Sum();
    }
}
