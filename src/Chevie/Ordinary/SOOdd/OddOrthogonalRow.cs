using System.Numerics;

namespace Chevie;

// OddDimension.ts (MIT, PROVENANCE.md). The same SO row supplies the
// degree and both fixed symbols before any scalar character is applied.
internal sealed class OddOrthogonalRow
{
    private readonly IReadOnlyList<SpCharacterFactor> factors;
    private readonly Lazy<LaurentPolynomial> degree;
    internal ReciprocalCharacterFamily Family { get; }
    private int Rank { get; }
    internal LaurentPolynomial Degree => degree.Value;

    internal OddOrthogonalRow(int rank, ReciprocalCharacterFamily family)
    {
        (Rank, Family) = (rank, family);
        factors = family.Orbits.Select(o => new SpCharacterFactor(o.Name, o.Degree, o.Sign, o.Partition.ToArray())).ToArray();
        degree = new(() => JordanDegree.OddOrthogonal(rank, family.Positive, family.Negative, factors));
    }

    internal void ValidateOrbits(SOOddJordanClass label, BigInteger fieldSize,
        IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        SpCharacterDomain.ValidateOrbits(label.Primary, factors.Select(f => (f.Degree, f.Sign)).ToArray(),
            fieldSize, phases, exponents);

    internal SOOddCharacterExpression Expression(SOOddJordanClass label, int maximumTerms)
    {
        if (label.Dimension / 2 != Rank)
            throw new ArgumentException("Character and class vector dimensions must agree.", nameof(label));
        return new(label, factors, Residual(Family.Positive), Residual(Family.Negative), maximumTerms: maximumTerms);

        static SpResidualCharacter? Residual(ReciprocalSymbol? symbol) =>
            symbol is null || symbol.Rank == 0 ? null : new(symbol.Rank, symbol.Index);
    }
}
