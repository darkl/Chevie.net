namespace Chevie;

// SymplecticCharacterExpression.ts and the orthogonal Jordan degree product
// in TsChevie (MIT, see PROVENANCE.md).
internal static class JordanDegree
{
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
