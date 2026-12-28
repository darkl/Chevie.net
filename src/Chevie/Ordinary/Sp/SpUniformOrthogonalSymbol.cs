namespace Chevie;

/// <summary>An ordered dual −1 symbol restricted to uniform orthogonal rows.</summary>
/// <remarks>Use <see cref="SpOrthogonalSymbol"/> for the full ordered family.</remarks>
public sealed class SpUniformOrthogonalSymbol : SpOrthogonalSymbol
{
    /// <summary>Copies the ordered beta sets and derives the rank and Witt sign.</summary>
    /// <exception cref="ArgumentNullException">A row is null.</exception>
    /// <exception cref="ArgumentException">Entries are negative or fail to increase strictly, the defect is odd or the rank is invalid.</exception>
    /// <exception cref="NotSupportedException">More than two entries occur in exactly one row.</exception>
    public SpUniformOrthogonalSymbol(IReadOnlyList<int> upper, IReadOnlyList<int> lower)
        : base(upper, lower)
    {
        if (!IsUniform)
            throw new NotSupportedException("Uniform orthogonal symbols have zero or two single entries.");
    }
}
