namespace Chevie;

// OrthogonalBlockClasses.ts and OrthogonalJordanData.ts (MIT, see PROVENANCE.md).
internal sealed record OrthogonalBlockChoice(int? WittSign, IReadOnlyList<string> Labels,
    Lazy<LaurentPolynomial> Centralizer)
{
    internal int Rank { get; init; }
    internal int[] Partition { get; init; } = [];
    internal int[] Columns { get; init; } = [];
    internal BCTableData? Data { get; init; }
    internal bool Identity => Partition.Length == 0 || Partition[0] == 1;

    internal static IEnumerable<OrthogonalBlockChoice> Enumerate(int rank, int? witt)
    {
        var order = new Lazy<LaurentPolynomial>(() => FactorOrder(rank, witt));
        if (rank == 0 || rank == 1 && witt != null)
        {
            yield return new(witt, Array.AsReadOnly(new[] { rank == 0 ? "1" : "11" }), order)
                { Rank = rank, Partition = Enumerable.Repeat(1, witt == null ? 1 : 2).ToArray() };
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
            }))
            {
                Rank = rank,
                Partition = data.Supports[data.Classes[column].Geometric].Partition,
                Columns = orbit.ToArray(),
                Data = data
            };
        }
    }

    internal static LaurentPolynomial JordanCentralizer(OrthogonalBlockChoice plus,
        OrthogonalBlockChoice? minus, IReadOnlyList<SpPrimary> primary)
    {
        var stabilizer = minus != null && minus.Labels.Count == 1 ? 2 : 1;
        return stabilizer * FixedCentralizer(new[] { plus, minus }.OfType<OrthogonalBlockChoice>(), primary);
    }

    internal static LaurentPolynomial FixedCentralizer(IEnumerable<OrthogonalBlockChoice> blocks,
        IReadOnlyList<SpPrimary> primary, bool semisimple = false)
    {
        var order = LaurentPolynomial.One;
        foreach (var b in blocks) order *= semisimple ? FactorOrder(b.Rank, b.WittSign) : b.Centralizer.Value;
        foreach (var p in primary)
            order *= TypeAJordanData.PrimaryCentralizer(semisimple ? Enumerable.Repeat(1, p.Multiplicity).ToArray()
                : p.Partition, p.Degree, p.Sign == -1);
        return order;
    }

    internal static LaurentPolynomial FactorOrder(int rank, int? witt)
    {
        if (witt == null) return SpJordanClass.GroupOrder(rank);
        var q = LaurentPolynomial.Variable;
        var order = q.Pow(checked(rank * (rank - 1))) * (q.Pow(rank) - witt.Value);
        for (var i = 1; i < rank; i++) order *= q.Pow(2 * i) - 1;
        return order;
    }
}
