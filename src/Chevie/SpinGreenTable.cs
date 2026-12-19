using static Chevie.BCLabels;

namespace Chevie;

/// <summary>Generalized Green functions for split Spin(2n + 1, q) in odd characteristic.</summary>
/// <remarks>
/// In ranks at least two, rows inflated from SO precede the faithful Springer series.
/// A faithful row has opposite values on the two central lifts and vanishes on noncentral lifts.
/// The columns agree with <see cref="UnipotentValues.Spin"/>. Green entries use v = √q
/// and class sizes use q.
/// </remarks>
public sealed class SpinGreenTable
{
    private readonly SquareRootPolynomial[,] values;

    /// <summary>Relative Weyl class labels in Springer order. From rank two, faithful rows start with spin[-1].</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types in row order. Spin(3) uses RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Type A₁ cycle partitions for Spin(3), empty for the cuspidal row and all higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels in component class order.</summary>
    /// <remarks>
    /// From rank two, a partition with distinct odd parts has central lifts <c>(1)</c> and <c>(z)</c>.
    /// Each has half the size of the corresponding SO class. A suffix such as <c>(lift(11,2))</c>
    /// identifies a noncentral lift with unchanged size.
    /// </remarks>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in the orthogonal quotient. Spin(3) uses partitions of two.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric and component class indices in column order.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact Green value in v = √q at a zero-based row and column.</summary>
    public SquareRootPolynomial this[int row, int column] => values[row, column];

    internal SpinGreenTable(int dimension)
    {
        var data = SpinBColumns.BaseData(dimension);
        var (names, partitions, pairs) = data.GreenRowLabels();
        var initial = data.GreenValues((p, shift) => new SquareRootPolynomial(p, shift));
        var columns = new SpinBColumns(data);
        ColumnNames = columns.Names;
        Classes = columns.Classes;
        ColumnPartitions = columns.Partitions;
        ClassSizes = columns.Sizes;
        if (data.Rank == 1)
        {
            (RowNames, RowPartitions, RowBipartitions) = (names, partitions, pairs);
            values = initial;
            return;
        }

        // Inflate the SO rows, repeating the identity point on the two central lifts.
        var rows = names.ToList();
        var cycles = pairs.ToList();
        values = new SquareRootPolynomial[Classes.Count, Classes.Count];
        for (var i = 0; i < names.Count; i++)
            for (var j = 0; j < Classes.Count; j++)
                values[i, j] = initial[i, columns.Sources[j]];

        // One faithful component character per covered support, with opposite
        // values on 1 and z. Apply the cuspidal shift in v after expansion.
        var zero = new SquareRootPolynomial(LaurentPolynomial.Zero, 0);
        foreach (var (basis, ordered) in SpinBSpringer.Series(data.Weyl, columns.Systems))
        {
            var (local, _) = data.LocalRows(basis, ordered.Select(s => s.Support).ToArray(), green: true);
            var shift = data.Rank - basis.Rank;
            for (var i = 0; i < basis.Cycles.Length; i++)
            {
                var row = rows.Count;
                var pair = basis.Cycles[i].Pair;
                rows.Add("spin[-1]:" + GreenRowName('B', basis.Rank, pair));
                cycles.Add((Freeze(pair.Positive), Freeze(pair.Negative)));
                for (var j = 0; j < Classes.Count; j++) values[row, j] = zero;
                for (var k = 0; k < ordered.Length; k++)
                {
                    if (local[i, k].IsZero) continue;
                    var (_, column, degree) = ordered[k];
                    var value = degree * local[i, k];
                    values[row, column] = new(value, shift);
                    values[row, column + 1] = new(-value, shift);
                }
            }
        }
        RowNames = rows.AsReadOnly();
        RowBipartitions = cycles.AsReadOnly();
        RowPartitions = EmptyPartitions(rows.Count);
    }
}
