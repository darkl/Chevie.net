namespace Chevie;

// OrthogonalBlockGreen.ts and OrthogonalTraceMatches.ts (MIT, see PROVENANCE.md).
// Keep connected Green columns and the nonsplit interval-character correction separate.
internal sealed class OrthogonalGreen
{
    private readonly Dictionary<(OrthogonalBlockChoice, int), SortedDictionary<int[], LaurentPolynomial[]>> rows = [];

    internal LaurentPolynomial Value(OrthogonalBlockChoice block, int defect, int[] cycles)
    {
        var localRank = defect * defect / 2;
        if (localRank == 0) return PrincipalTransports(block, cycles).Total;
        var row = Row(block, Math.Abs(defect), cycles);

        var point = block.Data!.Classes[block.Columns[0]].Component;
        var offset = block.Columns[0] - point;
        var result = row[TraceColumn(block, Math.Abs(defect), offset, point)];
        if (block.WittSign == -1)
        {
            var (masks, order) = CorrectedMasks(block.Partition, Math.Abs(defect));
            if (masks.Count != 0)
            {
                var projection = LaurentPolynomial.Zero;
                for (var j = 0; j < order; j++)
                {
                    var weight = masks.Sum(m => System.Numerics.BitOperations.PopCount((uint)(m & (point ^ j))) % 2 == 0 ? 1 : -1);
                    projection += weight * row[TraceColumn(block, Math.Abs(defect), offset, j)];
                }
                result -= projection * new Rational(2, order);
            }
        }
        if (block.WittSign != null)
        {
            var sign = defect > 0 ? block.WittSign.Value : cycles.Aggregate(1, (v, c) => v * Math.Sign(c));
            result *= sign;
        }
        return result;
    }

    internal DeterminantTransport PrincipalTransports(OrthogonalBlockChoice block, int[] cycles)
    {
        LaurentPolynomial value;
        if (block.Identity)
        {
            var q = LaurentPolynomial.Variable;
            var order = block.WittSign is null ? SpJordanClass.GroupOrder(block.Rank)
                : OrthogonalBlockChoice.FactorOrder(block.Rank, block.WittSign);
            value = order * q.Pow(-order.Valuation);
            foreach (var c in cycles) value = value.DivideExact(q.Pow(Math.Abs(c)) - Math.Sign(c));
            var parity = block.Rank - (block.WittSign == -1 ? 1 : 0) - cycles.Count(c => c > 0);
            if (parity % 2 != 0) value = -value;
            return new(value, block.WittSign == null ? LaurentPolynomial.Zero : value);
        }
        if (block.Data == null)
            return new(LaurentPolynomial.One, block.WittSign == null ? LaurentPolynomial.Zero : LaurentPolynomial.One);
        var row = Row(block, block.WittSign == null ? 1 : 0, cycles);
        value = row[block.Columns[0]];
        return new(value, block.WittSign == null ? LaurentPolynomial.Zero
            : row[block.Columns.Length == 2 ? block.Columns[1] : block.Columns[0]]);
    }

    private LaurentPolynomial[] Row(OrthogonalBlockChoice block, int defect, int[] cycles)
    {
        if (!rows.TryGetValue((block, defect), out var table))
        {
            table = new(TypeAPrimaryGreen.CycleOrder);
            var data = block.Data!;
            var local = defect * defect / 2;
            lock (data)
            {
                var series = data.RelativeSeries(local);
                var i = -1;
                foreach (var (pair, values) in data.RelativeGreenRows(series))
                {
                    // SO4 uses the native A1 × A1 pure-swap row. Higher
                    // ranks use the preferred second D fork.
                    i++;
                    if (series.Basis.Cycles[i].Constituent == (block.Rank == 2 && local == 0 ? 1 : 0)) continue;
                    table[pair.SignedLengths()] = values.Select(v => BCTableData.NormalizeInQ(v, local)).ToArray();
                }
            }
            rows.Add((block, defect), table);
        }
        return table[cycles];
    }

    private static int TraceColumn(OrthogonalBlockChoice block, int defect, int offset, int point)
    {
        var odd = block.Partition.Where(p => p % 2 == 1).ToArray();
        if (defect == 2 && block.WittSign != null && odd.Length == 4 && odd.Distinct().Count() == 4)
            point ^= (point & 1) << 1;
        return offset + point;
    }

    private static (List<int> Masks, int Order) CorrectedMasks(int[] partition, int defect)
    {
        var odd = partition.Where(p => p % 2 == 1).ToArray();
        var sizes = odd.Distinct().Order().ToArray();
        var order = 1 << Math.Max(0, sizes.Length - 1);
        var alternating = -1;
        var weights = sizes.Select(i => odd.Count(j => j == i) % 2 == 0 ? 0 : alternating = -alternating).ToArray();
        var masks = new List<int>();
        for (var m = 1; m < order; m++)
        {
            var n = weights.Select((w, j) => w * ((m * (1 << (j + 1)) / order) % 2)).Sum();
            var shortest = m >= order / 2;
            if (2 * Math.Abs(n) != defect || (n > 0) == shortest) continue;
            masks.Add(odd.Length == 4 && sizes.Length == 4 ? new[] { 0, 4, 6, 2, 7, 3, 1, 5 }[m] : m);
        }
        return (masks, order);
    }

}
