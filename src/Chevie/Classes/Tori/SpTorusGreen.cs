namespace Chevie;

// Centralizer Green factors for one Sp expression. See TsChevie LinearBlocks.ts,
// SymplecticBlockGreen.ts and SymplecticGreen.ts (MIT, see PROVENANCE.md).
internal sealed class SpTorusGreen
{
    private readonly TypeAPrimaryGreen linear = new();
    private readonly Dictionary<(int Rank, int CuspidalRank, bool CharacteristicTwo), SortedDictionary<int[], LaurentPolynomial[]>> symplectic = [];

    // Relative cycles are signed lengths. A linear factor uses the absolute
    // lengths after the matcher has checked the return signs.
    internal Func<int[], LaurentPolynomial> Linear(SpPrimary block)
    {
        if (block.Partition[0] == 1)
            return cycles =>
            {
                var parity = block.Sign == 1 ? block.Multiplicity - cycles.Length
                    : block.Multiplicity / 2 + cycles.Count(c => c % 2 == 0);
                var value = OrderQuotient(block.Multiplicity, block.Degree, block.Sign, cycles);
                return parity % 2 == 0 ? value : -value;
            };

        return cycles => linear.Column(block)[cycles.Select(Math.Abs).OrderDescending().ToArray()];
    }

    // Cuspidal rank zero gives the ordinary torus coefficient. For positive
    // cuspidal rank return the unshifted relative Green row for localization.
    internal Func<int[], LaurentPolynomial> SelfDual(SpSelfDualBlock block, int cuspidalRank = 0)
    {
        if (cuspidalRank == 0 && block.Partition[0] == 1)
            return cycles =>
            {
                var (sign, degree) = SpDegree(block.Rank, cycles);
                return sign * degree;
            };

        // Expansion of a Springer block writes only its own geometric supports.
        // An absent support has a zero column, without factoring the whole Green block.
        if (!block.SupportsSeries(cuspidalRank)) return _ => LaurentPolynomial.Zero;

        return cycles =>
        {
            if (!symplectic.TryGetValue((block.Rank, cuspidalRank, block.CharacteristicTwo), out var rows))
            {
                rows = new(TypeAPrimaryGreen.CycleOrder);
                var data = new BCTableData(2 * block.Rank, block.CharacteristicTwo ? BCFamily.SpCharacteristicTwo : BCFamily.SpOdd);
                foreach (var (pair, values) in data.SpGreenRows(cuspidalRank))
                    rows.Add(pair.SignedLengths(), values);
                symplectic.Add((block.Rank, cuspidalRank, block.CharacteristicTwo), rows);
            }
            return rows[cycles][block.Column];
        };
    }

    // The quotient of prime-to-p orders is monic. The sign of the Sp
    // induction is determined by the number of split torus cycles.
    internal static (int Sign, LaurentPolynomial Degree) SpDegree(int rank, int[] cycles)
    {
        var parity = rank - cycles.Count(c => c > 0);
        return (parity % 2 == 0 ? 1 : -1, OrderQuotient(rank, 1, null, cycles));
    }

    // The linear return sign is +1 for GL, −1 for GU and absent for Sp.
    private static LaurentPolynomial OrderQuotient(int rank, int degree, int? linearSign, int[] cycles)
    {
        var q = LaurentPolynomial.Variable;
        var numerator = LaurentPolynomial.One;
        for (var i = 1; i <= rank; i++)
        {
            var exponent = linearSign.HasValue ? degree * i : 2 * i;
            var sign = linearSign == -1 && i % 2 != 0 ? -1 : 1;
            numerator *= q.Pow(exponent) - sign;
        }
        var denominator = LaurentPolynomial.One;
        foreach (var cycle in cycles)
            denominator *= q.Pow(degree * Math.Abs(cycle)) - Math.Sign(cycle);
        return numerator.DivideExact(denominator);
    }
}
