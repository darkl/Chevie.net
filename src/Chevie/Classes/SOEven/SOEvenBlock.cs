namespace Chevie;

/// <summary>Orientation of a rational even SO class relative to the defining weights.</summary>
public enum SOOrientation
{
    /// <summary>A determinant-reversing centralizer identifies the two frames.</summary>
    Unique,
    /// <summary>The reference determinant-one frame.</summary>
    Even,
    /// <summary>The frame obtained by reversing one defining pair.</summary>
    Odd
}

/// <summary>A connected rational unipotent label on an even-dimensional fixed space.</summary>
/// <remarks>The two labels of a very-even orbit remain distinct. The ambient class
/// determines which simultaneous label changes are conjugate in SO.</remarks>
public sealed class SOEvenBlock
{
    internal OrthogonalBlockChoice Choice { get; }
    /// <summary>Positive rank of the fixed space.</summary>
    public int Rank => Choice.Rank;
    /// <summary>+1 for split and −1 for nonsplit.</summary>
    public int WittSign => Choice.WittSign!.Value;
    /// <summary>Chosen connected rational label in the native SO frame.</summary>
    public string UnipotentLabel { get; }
    /// <summary>All connected labels of the full isometry orbit, in reference order.</summary>
    public IReadOnlyList<string> Labels => Choice.Labels;
    /// <summary>Jordan partition in the vector representation.</summary>
    public IReadOnlyList<int> Partition { get; }
    /// <summary>Centralizer order inside the connected SO factor.</summary>
    public LaurentPolynomial ConnectedCentralizerOrder => Choice.Centralizer.Value;

    /// <summary>Validates a fixed-space form and an exact native rational label.</summary>
    /// <param name="rank">Positive rank of the even fixed space.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="unipotentLabel">Exact connected label, including the chosen member of a very-even pair.</param>
    /// <exception cref="ArgumentException">The rank, form or connected label is incompatible.</exception>
    public SOEvenBlock(int rank, int wittSign, string unipotentLabel)
        : this(Select(rank, wittSign, unipotentLabel), unipotentLabel) { }

    internal SOEvenBlock(OrthogonalBlockChoice choice, string? label = null)
    {
        Choice = choice;
        UnipotentLabel = label ?? choice.Labels[0];
        Partition = Array.AsReadOnly(choice.Partition);
    }

    internal SOEvenBlock At(int index) => new(Choice, Labels[index]);

    private static OrthogonalBlockChoice Select(int rank, int witt, string label)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        if (witt is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(witt));
        ArgumentNullException.ThrowIfNull(label);
        return OrthogonalBlockChoice.Enumerate(rank, witt).FirstOrDefault(c => c.Labels.Contains(label))
            ?? throw new ArgumentException("Unknown connected label for this orthogonal form.", nameof(label));
    }
}
