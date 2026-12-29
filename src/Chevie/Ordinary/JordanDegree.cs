using System.Numerics;

namespace Chevie;

// SymplecticCharacterExpression.ts and the orthogonal Jordan degree product
// in TsChevie (MIT, see PROVENANCE.md).
internal static class JordanDegree
{
    internal static BigInteger Evaluate(LaurentPolynomial degree, BigInteger fieldSize)
    {
        var value = degree.Evaluate(fieldSize);
        if (!value.IsInteger || value.Numerator.Sign <= 0)
            throw new ArithmeticException("Expected a positive integral character degree.");
        return value.Numerator;
    }

    private static LaurentPolynomial PrimeToP(LaurentPolynomial order) =>
        order * LaurentPolynomial.Variable.Pow(-order.Valuation);

    internal static LaurentPolynomial Compute(LaurentPolynomial ambientOrder,
        IEnumerable<(LaurentPolynomial Order, LaurentPolynomial Degree)> fixedFactors,
        IReadOnlyList<SpCharacterFactor> factors, int divisor = 1)
    {
        var q = LaurentPolynomial.Variable;
        var numerator = PrimeToP(ambientOrder);
        var denominator = LaurentPolynomial.One;
        foreach (var core in fixedFactors)
        {
            denominator *= PrimeToP(core.Order);
            numerator *= core.Degree;
        }
        foreach (var factor in factors)
        {
            numerator *= TypeACharacterExpansion.CharacterDegree(factor.Multiplicity, factor.Sign == -1,
                [(1, factor.Partition)]).Substitute(q.Pow(factor.Degree));
            for (var i = 1; i <= factor.Multiplicity; i++)
                denominator *= q.Pow(checked(factor.Degree * i)) - SpTorusPoints.ReturnSign(factor.Sign, i);
        }
        return numerator.DivideExact(denominator) * new Rational(1, divisor);
    }

    // The connected dual order gives the GSp row. An individual Sp row
    // divides by the component index precisely for a nondegenerate negative symbol.
    internal static LaurentPolynomial Symplectic(int rank, ReciprocalSymbol positive,
        ReciprocalSymbol? negative, IReadOnlyList<SpCharacterFactor> factors, bool individual)
    {
        var cores = new List<(LaurentPolynomial Order, LaurentPolynomial Degree)>();
        if (positive.Rank != 0)
            cores.Add((SpJordanClass.GroupOrder(positive.Rank), SymplecticResidual(positive)));
        var divisor = 1;
        if (negative != null)
        {
            var sign = (negative.Upper.Count - negative.Lower.Count) % 4 == 0 ? 1 : -1;
            var core = new SOEvenFixedCharacter(negative.Rank, sign, negative.Index);
            cores.Add((OrthogonalBlockChoice.FactorOrder(core.Rank, core.WittSign), core.Degree));
            if (individual && !negative.Upper.SequenceEqual(negative.Lower)) divisor = 2;
        }
        return Compute(SpJordanClass.GroupOrder(rank), cores, factors, divisor);
    }

    // The dual of odd SO has two symplectic fixed factors, both connected.
    internal static LaurentPolynomial OddOrthogonal(int rank, ReciprocalSymbol positive,
        ReciprocalSymbol? negative, IReadOnlyList<SpCharacterFactor> factors)
    {
        var cores = new List<(LaurentPolynomial Order, LaurentPolynomial Degree)>();
        foreach (var symbol in new[] { positive, negative }.OfType<ReciprocalSymbol>())
            if (symbol.Rank != 0)
                cores.Add((SpJordanClass.GroupOrder(symbol.Rank), SymplecticResidual(symbol)));
        return Compute(SpJordanClass.GroupOrder(rank), cores, factors);
    }

    // At the identity only the principal local traces contribute. Reuse the
    // existing Sp Fourier row and signed torus degree, without class matching.
    internal static LaurentPolynomial SymplecticResidual(ReciprocalSymbol symbol)
    {
        if (symbol.Rank == 0) return LaurentPolynomial.One;
        var row = new SpResidualCharacter(symbol.Rank, symbol.Index);
        var degree = LaurentPolynomial.Zero;
        foreach (var term in row.Expansion(0))
        {
            var (sign, value) = SpTorusGreen.SpDegree(symbol.Rank, term.Cycles);
            degree += sign * term.Weight * value;
        }
        return degree;
    }
}
