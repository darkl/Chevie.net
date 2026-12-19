namespace Chevie;

// Local GL or GU Green columns keyed by the physical cycle partition of the
// multiplicity m, before scaling by the orbit period d. See TsChevie's
// LinearBlocks.ts and TypeAGreenValues.ts (MIT, see PROVENANCE.md).
internal sealed class TypeAPrimaryGreen
{
    internal static IComparer<int[]> CycleOrder { get; } =
        Comparer<int[]>.Create((a, b) => a.AsSpan().SequenceCompareTo(b));

    private readonly Dictionary<(int Multiplicity, bool Unitary), GreenTable> tables = [];

    // A column belongs to a specific immutable partition in the profile.
    // Its return form depends on the ambient group as well as the degree.
    private readonly Dictionary<(int Degree, IReadOnlyList<int> Partition, bool Unitary),
        IReadOnlyDictionary<int[], LaurentPolynomial>> columns = [];

    internal IReadOnlyDictionary<int[], LaurentPolynomial> Column(TypeAJordanData label, TypeAPrimary primary) =>
        Column(primary.Degree, primary.Partition, label.UnitaryReturn(primary.Degree));

    // In Sp the trace sign determines the form, including in even degree.
    internal IReadOnlyDictionary<int[], LaurentPolynomial> Column(SpPrimary primary) =>
        Column(primary.Degree, primary.Partition, primary.Sign == -1);

    private IReadOnlyDictionary<int[], LaurentPolynomial> Column(int degree, IReadOnlyList<int> partition, bool twisted)
    {
        var key = (degree, partition, twisted);
        if (columns.TryGetValue(key, out var cached)) return cached;

        var result = new SortedDictionary<int[], LaurentPolynomial>(CycleOrder);
        var m = partition.Sum();
        if (m == 1)
        {
            // The torus has one length-one cycle even though the torus table displays [].
            result[new[] { 1 }] = LaurentPolynomial.One;
        }
        else
        {
            if (!tables.TryGetValue((m, twisted), out var green))
                tables[(m, twisted)] = green = twisted ? GreenTable.GU(m) : GreenTable.GL(m);
            var column = Enumerable.Range(0, green.ColumnPartitions.Count)
                .Single(j => green.ColumnPartitions[j].SequenceEqual(partition));
            var field = LaurentPolynomial.Variable.Pow(degree);
            // GU(2) displays the split A₁ table. Physical cycles require the
            // Ennola substitution here, already included in GU(m) for m ≥ 3.
            if (twisted && m == 2) field = -field;
            var substitute = field != LaurentPolynomial.Variable;
            for (var i = 0; i < green.RowPartitions.Count; i++)
            {
                var value = green[i, column];
                result[green.RowPartitions[i].ToArray()] = substitute ? value.Substitute(field) : value;
            }
        }
        return columns[key] = result;
    }
}
