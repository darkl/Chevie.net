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
        var symmetric = new SymmetricCharacters();
        var shapes = symmetric.Partitions(label.Dimension);
        var terms = TorusTerms(label.Primary);
        values = new LaurentPolynomial[shapes.Length];
        for (var i = 0; i < shapes.Length; i++)
        {
            var sum = LaurentPolynomial.Zero;
            foreach (var (cycles, coefficient) in terms)
            {
                var trace = symmetric.Character(shapes[i], cycles);
                if (!trace.IsZero) sum += new Rational(trace) * coefficient;
            }
            values[i] = sum;
        }

        // The rank-zero Weyl group uses the empty partition as its display label.
        if (label.Dimension == 1)
        {
            RowPartitions = Array.AsReadOnly<IReadOnlyList<int>>([Array.Empty<int>()]);
            RowNames = Array.AsReadOnly(["Id"]);
        }
        else
        {
            RowPartitions = Array.AsReadOnly(shapes.Select(Array.AsReadOnly).ToArray());
            RowNames = Array.AsReadOnly(shapes.Select(PartitionLabels.Compact).ToArray());
        }
    }

    // Group TsChevie's LinearCharacterExpansion by relative cycle type (MIT, see PROVENANCE.md).
    // For trivial theta, assigning cycles to the marked components cancels the permutation
    // factors for equal cycles in the Weyl average. Each length d*r has d phases, cancelling
    // the factor d. The remaining denominator is the product of the local centralizers z_rho.
    private static SortedDictionary<int[], LaurentPolynomial> TorusTerms(IReadOnlyList<GLPrimary> primary)
    {
        var order = Comparer<int[]>.Create((a, b) => a.AsSpan().SequenceCompareTo(b));
        var terms = new SortedDictionary<int[], LaurentPolynomial>(order) { [Array.Empty<int>()] = 1 };
        var tables = new Dictionary<int, GreenTable>();
        foreach (var p in primary)
        {
            var next = new SortedDictionary<int[], LaurentPolynomial>(order);
            foreach (var (local, weight) in PrimaryTerms(p, tables))
                foreach (var (previous, coefficient) in terms)
                {
                    var cycles = previous.Concat(local).OrderDescending().ToArray();
                    next[cycles] = next.GetValueOrDefault(cycles, LaurentPolynomial.Zero) + coefficient * weight;
                }
            terms = next;
        }
        return terms;
    }

    // A partition rho of the multiplicity contributes Q_rho(q^d) / z_rho at cycle type d*rho.
    private static IEnumerable<(int[] Cycles, LaurentPolynomial Weight)> PrimaryTerms(
        GLPrimary p, Dictionary<int, GreenTable> tables)
    {
        if (p.Multiplicity == 1)
        {
            yield return ([p.Degree], LaurentPolynomial.One);
            yield break;
        }

        if (!tables.TryGetValue(p.Multiplicity, out var green))
            tables[p.Multiplicity] = green = GreenTable.GL(p.Multiplicity);
        var column = Enumerable.Range(0, green.ColumnPartitions.Count)
            .Single(j => green.ColumnPartitions[j].SequenceEqual(p.Partition));
        var field = LaurentPolynomial.Variable.Pow(p.Degree);
        for (var i = 0; i < green.RowPartitions.Count; i++)
        {
            var value = green[i, column];
            if (value.IsZero) continue;
            var relative = green.RowPartitions[i].ToArray();
            var weight = new Rational(1, SymmetricCharacters.Centralizer(relative));
            yield return (relative.Select(r => p.Degree * r).ToArray(), value.Substitute(field) * weight);
        }
    }
}
