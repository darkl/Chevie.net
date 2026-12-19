using System.Globalization;

namespace Chevie;

// Unitary conventions from TsChevie and Chevie.jl (MIT, see PROVENANCE.md).
// Frank Luebeck & Jean Michel (C) 1992–2001, Jean Michel and contributors
// (C) 2025, Elad Zelingher (C) 2026.
internal static class UnitaryTypeA
{
    // Operate on fresh split factors before publishing the immutable table.
    internal static void ApplyEnnola(LaurentPolynomial[,] values, LaurentPolynomial[] sizes)
    {
        var minusQ = -LaurentPolynomial.Variable;
        for (var j = 0; j < sizes.Length; j++)
        {
            sizes[j] = sizes[j].Substitute(minusQ);
            for (var i = 0; i < values.GetLength(0); i++)
                values[i, j] = values[i, j].Substitute(minusQ);
        }
    }

    internal static string PartitionName(int[] parts)
    {
        var digits = parts.Select(i => i.ToString(CultureInfo.InvariantCulture));
        return parts.Length > 0 && parts[0] >= 10 ? "(" + string.Join(",", digits) + ")" : string.Concat(digits);
    }

    // The two runners of an even-length beta-set give the 2-quotient.
    // Their charge determines the staircase 2-core and the relative series.
    internal static string CharacterName(int[] partition)
    {
        var length = partition.Length + partition.Length % 2;
        List<int>[] runners = [[], []];
        for (var i = 0; i < length; i++)
        {
            var beta = (i < partition.Length ? partition[i] : 0) + length - i - 1;
            runners[beta % 2].Add(beta / 2);
        }

        var charge = runners[0].Count - runners[1].Count;
        var core = charge > 0 ? charge - 1 : -charge;
        var size = core * (core + 1) / 2;
        var rank = (partition.Sum() - size) / 2;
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
            : PartitionName(first) + "." + PartitionName(second);
        return size <= 1 ? relative : cuspidal + ":" + relative;
    }
}
