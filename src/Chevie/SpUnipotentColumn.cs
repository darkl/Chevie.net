namespace Chevie;

/// <summary>Exact unipotent irreducible character values on a single symplectic Jordan class for odd q.</summary>
/// <remarks>
/// Construct with <see cref="UnipotentValues.SpOnClass"/>. The primary partitions,
/// trace degrees and signs, and the two rational self-dual labels determine the values.
/// Individual eigenvalues are unnecessary. The zero-based row index also selects
/// the same character in <see cref="SpResidualCharacter"/> at rank <c>label.Dimension / 2</c>.
/// </remarks>
public sealed class SpUnipotentColumn
{
    private readonly LaurentPolynomial[] values;

    /// <summary>The supplied class, including the rational component at each self-dual eigenvalue.</summary>
    public SpJordanClass Class { get; }

    /// <summary>Normalized character labels in the row order of <see cref="UnipotentValues.Sp(int)"/>.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Increasing beta sets in each symbol, empty in rank one.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> RowSymbols { get; }

    /// <summary>Character partitions in rank one, empty partitions in higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>The polynomial in q with exact rational coefficients at a zero-based character row.</summary>
    public LaurentPolynomial this[int row] => values[row];

    internal SpUnipotentColumn(SpJordanClass label)
    {
        ArgumentNullException.ThrowIfNull(label);
        Class = label;
        if (label.Primary.Count == 0 && label.SelfDual.Count == 1)
        {
            // Unipotent characters have trivial central character at −I.
            var table = UnipotentValues.Sp(label.Dimension);
            RowNames = table.RowNames;
            RowSymbols = table.RowSymbols;
            RowPartitions = table.RowPartitions;
            values = Enumerable.Range(0, RowNames.Count).Select(i => table[i, label.SelfDual[0].Column]).ToArray();
            return;
        }

        var weyl = new SignedCharacters();
        var almost = SpJordanTraces.Compute(label, weyl);
        (RowNames, RowPartitions, RowSymbols, var rows) =
            BCTableData.CharacterRows(label.Dimension / 2, weyl, almost);
        values = rows.Select(row => row[0]).ToArray();
    }
}
