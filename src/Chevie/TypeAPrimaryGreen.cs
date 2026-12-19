namespace Chevie;

// Local GL or GU Green columns keyed by the physical cycle partition of the
// multiplicity m, before scaling by the orbit period d. See TsChevie's
// LinearBlocks.ts and TypeAGreenValues.ts (MIT, see PROVENANCE.md).
internal sealed class TypeAPrimaryGreen(bool unitary)
{
    internal static IComparer<int[]> CycleOrder { get; } =
        Comparer<int[]>.Create((a, b) => a.AsSpan().SequenceCompareTo(b));

    private readonly Dictionary<(int Multiplicity, bool Unitary), GreenTable> tables = [];
    private readonly Dictionary<TypeAPrimary, SortedDictionary<int[], LaurentPolynomial>> columns = [];

    internal IReadOnlyDictionary<int[], LaurentPolynomial> Column(TypeAPrimary primary)
    {
        if (columns.TryGetValue(primary, out var cached)) return cached;

        var result = new SortedDictionary<int[], LaurentPolynomial>(CycleOrder);
        var m = primary.Multiplicity;
        if (m == 1)
        {
            // The torus has one length-one cycle even though the torus table displays [].
            result[new[] { 1 }] = LaurentPolynomial.One;
        }
        else
        {
            // Under x ↦ x^(−q), the d-th return is unitary exactly for odd d.
            var twisted = unitary && primary.Degree % 2 != 0;
            if (!tables.TryGetValue((m, twisted), out var green))
                tables[(m, twisted)] = green = twisted ? GreenTable.GU(m) : GreenTable.GL(m);
            var column = Enumerable.Range(0, green.ColumnPartitions.Count)
                .Single(j => green.ColumnPartitions[j].SequenceEqual(primary.Partition));
            var field = LaurentPolynomial.Variable.Pow(primary.Degree);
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
        return columns[primary] = result;
    }
}
