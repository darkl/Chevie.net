namespace Chevie;

// Unitary conventions from TsChevie and Chevie.jl (MIT, see PROVENANCE.md).
// Frank Luebeck & Jean Michel (C) 1992–2001, Jean Michel and contributors
// (C) 2025, Elad Zelingher (C) 2026.
internal static class UnitaryTypeA
{
    // Operate on fresh split factors before publishing the immutable table.
    internal static void ApplyEnnola(LaurentPolynomial[,] values, LaurentPolynomial[] sizes, TypeARows rows)
    {
        var minusQ = -LaurentPolynomial.Variable;
        for (var j = 0; j < sizes.Length; j++)
            sizes[j] = sizes[j].Substitute(minusQ);

        for (var i = 0; i < values.GetLength(0); i++)
        {
            // Only character rows have the sign (-1)^A, where A is the highest
            // exponent in the degree polynomial in the identity column.
            var negate = rows == TypeARows.Characters && values[i, 0].Degree % 2 != 0;
            for (var j = 0; j < sizes.Length; j++)
            {
                var value = values[i, j].Substitute(minusQ);
                values[i, j] = negate ? -value : value;
            }
        }
    }

    // The two runners of an even-length beta-set give the 2-quotient.
    // Their charge determines the staircase 2-core and the relative series.
    internal static (int Core, int CoreSize, int Rank, List<int>[] Runners) TwoRunnerData(IReadOnlyList<int> partition)
    {
        var length = partition.Count + partition.Count % 2;
        List<int>[] runners = [[], []];
        for (var i = 0; i < length; i++)
        {
            var beta = (i < partition.Count ? partition[i] : 0) + length - i - 1;
            runners[beta % 2].Add(beta / 2);
        }

        var charge = runners[0].Count - runners[1].Count;
        var core = charge > 0 ? charge - 1 : -charge;
        var size = core * (core + 1) / 2;
        var rank = (partition.Sum() - size) / 2;
        return (core, size, rank, runners);
    }

    internal static string CharacterName(int[] partition)
    {
        var (core, size, rank, runners) = TwoRunnerData(partition);
        var cuspidal = FormattableString.Invariant($"^2A{size - 1}");
        if (rank == 0) return cuspidal;

        static int[] Quotient(List<int> runner) =>
            runner.Select((x, i) => x - runner.Count + i + 1).Where(x => x != 0).ToArray();

        var first = Quotient(runners[0]);
        var second = Quotient(runners[1]);
        if (core % 2 == 0) (first, second) = (second, first);

        // CHEVIE's C2 to B2 root interchange exchanges two linear labels.
        if (core == 0 && rank == 2)
        {
            if (first is [1, 1]) return ".2";
            if (second is [2]) return "11.";
        }

        var relative = rank == 1
            ? (first.Length == 0 ? "11" : "2")
            : PartitionLabels.Name(first) + "." + PartitionLabels.Name(second);
        return size <= 1 ? relative : cuspidal + ":" + relative;
    }
}
