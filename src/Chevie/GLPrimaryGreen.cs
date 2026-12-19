namespace Chevie;

// Local GL_m(q^d) Green columns, shared within one evaluation. The keys are relative
// cycle partitions of m, before multiplying the cycle lengths by the orbit degree d.
internal sealed class GLPrimaryGreen
{
    internal static IComparer<int[]> CycleOrder { get; } =
        Comparer<int[]>.Create((a, b) => a.AsSpan().SequenceCompareTo(b));

    private readonly Dictionary<int, GreenTable> tables = [];
    private readonly Dictionary<GLPrimary, SortedDictionary<int[], LaurentPolynomial>> columns = [];

    internal IReadOnlyDictionary<int[], LaurentPolynomial> Column(GLPrimary primary)
    {
        if (columns.TryGetValue(primary, out var cached)) return cached;

        var result = new SortedDictionary<int[], LaurentPolynomial>(CycleOrder);
        var m = primary.Multiplicity;
        if (m == 1)
        {
            // The torus has one length-one cycle even though the GL(1) table displays [].
            result[new[] { 1 }] = LaurentPolynomial.One;
        }
        else
        {
            if (!tables.TryGetValue(m, out var green))
                tables[m] = green = GreenTable.GL(m);
            var column = Enumerable.Range(0, green.ColumnPartitions.Count)
                .Single(j => green.ColumnPartitions[j].SequenceEqual(primary.Partition));
            var field = LaurentPolynomial.Variable.Pow(primary.Degree);
            for (var i = 0; i < green.RowPartitions.Count; i++)
            {
                var value = green[i, column];
                result[green.RowPartitions[i].ToArray()] = primary.Degree == 1 ? value : value.Substitute(field);
            }
        }
        return columns[primary] = result;
    }
}
