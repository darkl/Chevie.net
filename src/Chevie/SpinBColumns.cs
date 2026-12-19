namespace Chevie;

// Rational class projection in TsChevie SpinValues.ts (MIT, see PROVENANCE.md).
/// <summary>Rational Spin classes and their source columns for both type B tables.</summary>
internal sealed class SpinBColumns
{
    internal IReadOnlyList<string> Names { get; }
    internal IReadOnlyList<IReadOnlyList<int>> Partitions { get; }
    internal IReadOnlyList<(int Geometric, int Component)> Classes { get; }
    internal IReadOnlyList<LaurentPolynomial> Sizes { get; }
    internal int[] Sources { get; }
    internal SpinBSpringer.Faithful[] Systems { get; }

    /// <summary>Spin(3) uses the simply connected A₁ datum directly. Higher ranks start with SO.</summary>
    internal static BCTableData BaseData(int dimension) =>
        dimension == 3 ? new BCTableData(2) : new BCTableData(dimension, BCFamily.SOOdd);

    /// <summary>Lift the rational columns after the base calculation has supplied their sizes.</summary>
    internal SpinBColumns(BCTableData data)
    {
        var sizes = data.CheckedSizes();
        if (data.Rank == 1)
        {
            Names = data.ColumnNames;
            Classes = data.Classes;
            Partitions = data.ColumnPartitions;
            Sizes = sizes;
            Sources = Enumerable.Range(0, Classes.Count).ToArray();
            Systems = [];
            return;
        }

        var (columns, systems) = SpinBSpringer.Lift(data);
        Systems = systems;
        Sources = columns.Select(c => c.Source).ToArray();
        Names = Array.AsReadOnly(columns.Select(c => c.Name).ToArray());
        Classes = Array.AsReadOnly(columns.Select(c => (c.Geometric, c.Component)).ToArray());
        Partitions = Array.AsReadOnly(columns.Select(c => data.ColumnPartitions[c.Source]).ToArray());
        Sizes = Array.AsReadOnly(columns.Select(c => c.HalfSize
            ? new Rational(1, 2) * sizes[c.Source] : sizes[c.Source]).ToArray());
    }
}
