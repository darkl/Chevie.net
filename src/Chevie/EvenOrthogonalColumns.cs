using static Chevie.BCLabels;

namespace Chevie;

/// <summary>Rational class order shared by even-dimensional SO tables.</summary>
internal sealed class EvenOrthogonalColumns
{
    internal IReadOnlyList<string> Names { get; }
    internal IReadOnlyList<IReadOnlyList<int>> Partitions { get; }
    internal IReadOnlyList<(int Geometric, int Component)> Classes { get; }
    private readonly Lazy<IReadOnlyList<LaurentPolynomial>> sizes;
    internal IReadOnlyList<LaurentPolynomial> Sizes => sizes.Value;
    internal IReadOnlyList<IReadOnlyList<int>> EpsilonZeroParts { get; }
    internal int[] Order { get; }

    internal EvenOrthogonalColumns(BCTableData data)
    {
        // A catalog can request the native labels without computing Green rows.
        if (data.Rank >= 4)
        {
            Names = data.ColumnNames;
            Partitions = data.ColumnPartitions;
            Classes = data.Classes;
            sizes = new(data.CheckedSizes);
            EpsilonZeroParts = data.EpsilonZeroParts;
            Order = [];
            return;
        }

        // D₂ = A₁ × A₁ puts the two split supports before the regular support.
        // Exchanging the factors leaves only diagonal supports in the nonsplit form.
        // D₃ = A₃ orders the supports by partitions of four in both forms.
        Order = data.Rank switch
        {
            2 when data.TwistedD => Enumerable.Range(0, data.Classes.Count).ToArray(),
            2 when data.CharacteristicTwo => [0, 2, 3, 1],
            2 => [0, 3, 4, 1, 2],
            3 when data.CharacteristicTwo => [0, 2, 1, 4, 3],
            _ => [0, 3, 1, 2, 6, 4, 5]
        };
        var groups = Order.GroupBy(j => data.Classes[j].Geometric).ToArray();
        Classes = Array.AsReadOnly(groups.SelectMany((group, i) =>
            group.Select(j => (i, data.Classes[j].Component))).ToArray());
        var typeA = data.Rank == 3 ? new SymmetricCharacters().Partitions(4) : null;
        var supportNames = typeA is null ? ProductNames(",", data.TwistedD) : typeA.Select(PartitionLabels.Name).ToArray();
        Names = Array.AsReadOnly(Classes.Select(c =>
            ClassName(supportNames[c.Geometric], groups[c.Geometric].Count(), c.Component)).ToArray());
        Partitions = typeA is null ? Reorder(data.ColumnPartitions, Order)
            : Array.AsReadOnly(Classes.Select(c => Freeze(typeA[c.Geometric])).ToArray());
        // Only the product labels retain the vector-module epsilon marks.
        // The A₃ partitions of four have no marked parts.
        EpsilonZeroParts = !data.CharacteristicTwo ? []
            : typeA is null ? Reorder(data.EpsilonZeroParts, Order) : EmptyPartitions(Order.Length);
        sizes = new(() => Reorder(data.CheckedSizes(), Order));
    }

    internal static string[] ProductNames(string separator, bool diagonal = false)
    {
        var factors = new SymmetricCharacters().Partitions(2).Select(PartitionLabels.Name).ToArray();
        return (from left in factors
                from right in factors
                where !diagonal || left == right
                select left + separator + right).ToArray();
    }

    internal static IReadOnlyList<T> Reorder<T>(IReadOnlyList<T> items, int[] indices) =>
        Array.AsReadOnly(indices.Select(i => items[i]).ToArray());
}
