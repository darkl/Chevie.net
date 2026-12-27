namespace Chevie;

// OrthogonalBlockClasses.ts and OrthogonalJordanData.ts (MIT, see PROVENANCE.md).
internal sealed record OrthogonalBlockChoice(int? WittSign, IReadOnlyList<string> Labels,
    Lazy<LaurentPolynomial> Centralizer)
{
    internal static IEnumerable<OrthogonalBlockChoice> Enumerate(int rank, int? witt)
    {
        var order = new Lazy<LaurentPolynomial>(() => FactorOrder(rank, witt));
        if (rank == 0 || rank == 1 && witt != null)
        {
            yield return new(witt, Array.AsReadOnly(new[] { rank == 0 ? "1" : "11" }), order);
            yield break;
        }

        var family = witt switch { null => BCFamily.SOOdd, 1 => BCFamily.SOPlus, _ => BCFamily.SOMinus };
        var data = new BCTableData(checked(2 * rank + (witt == null ? 1 : 0)), family);
        var columns = witt == null ? null : new EvenOrthogonalColumns(data);
        var names = columns?.Names ?? data.ColumnNames;
        var raw = Enumerable.Range(0, data.Classes.Count).ToArray();
        var native = (int[])raw.Clone();
        if (columns?.Order.Length > 0)
            for (var i = 0; i < native.Length; i++) native[columns.Order[i]] = i;

        // Visit supports in Springer order. Match the connected labels in
        // native order, including the A₁ × A₁ and A₃ presentations in low rank.
        foreach (var orbit in raw.GroupBy(i => (PartitionLabels.Cycles(data.ColumnPartitions[i].ToArray()),
                     data.Classes[i].Component)))
        {
            var labels = orbit.Select(i => native[i]).Order().Select(j => names[j]).ToArray();
            var column = orbit.First();
            yield return new(witt, Array.AsReadOnly(labels), new(() =>
            {
                if (data.ColumnPartitions[column][0] == 1) return order.Value;
                lock (data) return order.Value.DivideExact(data.SingleClassSize(column));
            }));
        }
    }

    private static LaurentPolynomial FactorOrder(int rank, int? witt)
    {
        if (witt == null) return SpJordanClass.GroupOrder(rank);
        var q = LaurentPolynomial.Variable;
        var order = q.Pow(checked(rank * (rank - 1))) * (q.Pow(rank) - witt.Value);
        for (var i = 1; i < rank; i++) order *= q.Pow(2 * i) - 1;
        return order;
    }
}
