namespace Chevie;

/// <summary>Exact values of the unipotent irreducible characters on one rational Jordan class of GL.</summary>
/// <remarks>Use <see cref="UnipotentValues.GLOnClass"/> to construct a column.</remarks>
public sealed class GLUnipotentColumn
{
    private readonly LaurentPolynomial[] values;

    /// <summary>The supplied class, with its original order of named orbits.</summary>
    public GLJordanClass Class { get; }

    /// <summary>Character partitions in the order of <see cref="UnipotentValues.GL(int)"/>, with [] for GL(1).</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Compact character labels, starting with Steinberg and ending with the trivial character.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>The polynomial in q for a zero-based character row.</summary>
    public LaurentPolynomial this[int row] => values[row];

    internal GLUnipotentColumn(GLJordanClass label)
    {
        ArgumentNullException.ThrowIfNull(label);
        Class = label;
        (RowPartitions, RowNames, values) = TypeAUnipotentColumn.Compute(
            label.Dimension, label.Primary.Select(p => p.Data), unitary: false);
    }
}
