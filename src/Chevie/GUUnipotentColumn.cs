namespace Chevie;

/// <summary>Exact values of the unipotent irreducible characters on one rational Jordan class of GU.</summary>
/// <remarks>
/// Construct with <see cref="UnipotentValues.GUOnClass"/>. The polynomials depend on the
/// signed orbit lengths and Jordan partitions. The orbit names retain their input order
/// in <see cref="Class"/> and have no effect on a unipotent character value.
/// </remarks>
public sealed class GUUnipotentColumn
{
    private readonly LaurentPolynomial[] values;

    /// <summary>The supplied class, with its original order of named orbits.</summary>
    public GUJordanClass Class { get; }

    /// <summary>Character partitions in the order of <see cref="UnipotentValues.GU(int)"/>, with [] for GU(1).</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Unitary character labels in table order, including the cuspidal series where applicable.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>The polynomial in q for a zero-based character row.</summary>
    public LaurentPolynomial this[int row] => values[row];

    internal GUUnipotentColumn(GUJordanClass label)
    {
        ArgumentNullException.ThrowIfNull(label);
        Class = label;
        (RowPartitions, RowNames, values) = TypeAUnipotentColumn.Compute(
            label.Dimension, label.Primary.Select(p => p.Data), unitary: true);
    }
}
