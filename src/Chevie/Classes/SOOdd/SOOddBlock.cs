namespace Chevie;

/// <summary>A rational unipotent class on an odd-dimensional orthogonal fixed space.</summary>
/// <remarks>The discriminant belongs to the ambient class mark. Rank zero is a line;
/// the native SO(3) labels use its A1 presentation.</remarks>
public sealed class SOOddBlock
{
    internal OrthogonalBlockChoice Choice { get; }
    /// <summary>Nonnegative rank of the connected SO factor.</summary>
    public int Rank => Choice.Rank;
    /// <summary>Odd vector dimension 2 Rank + 1.</summary>
    public int Dimension => checked(2 * Rank + 1);
    /// <summary>First native rational label in this isometry orbit.</summary>
    public string UnipotentLabel => Choice.Labels[0];
    /// <summary>Native connected labels in reference order.</summary>
    public IReadOnlyList<string> Labels => Choice.Labels;
    /// <summary>Jordan partition in the odd vector representation.</summary>
    public IReadOnlyList<int> Partition { get; }
    /// <summary>Exact centralizer order in the connected SO factor.</summary>
    public LaurentPolynomial ConnectedCentralizerOrder => Choice.Centralizer.Value;

    /// <summary>Selects a native label, including 1 for a line.</summary>
    /// <param name="rank">Nonnegative connected orthogonal rank.</param>
    /// <param name="unipotentLabel">Exact native rational unipotent label.</param>
    public SOOddBlock(int rank, string unipotentLabel)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(rank);
        ArgumentNullException.ThrowIfNull(unipotentLabel);
        Choice = OrthogonalBlockChoice.Enumerate(rank, null).FirstOrDefault(c => c.Labels.Contains(unipotentLabel))
            ?? throw new ArgumentException("Unknown native label on this odd orthogonal space.", nameof(unipotentLabel));
        Partition = Array.AsReadOnly(Choice.Partition);
    }

    internal SOOddBlock(OrthogonalBlockChoice choice)
    {
        Choice = choice;
        Partition = Array.AsReadOnly(choice.Partition);
    }
}
