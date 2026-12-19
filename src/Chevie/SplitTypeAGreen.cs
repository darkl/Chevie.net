using System.Numerics;

namespace Chevie;

// Split type-A conventions from TsChevie, Chevie.jl and GenLinearAlgebra.jl.
// Copyright (c) 2026 Elad Zelingher and (c) 2025 Jean Michel and contributors.
// MIT licenses and file references are listed in PROVENANCE.md.
internal static class SplitTypeAGreen
{
    // X already contains the unipotent character restrictions. Only Green
    // functions need the additional transpose-character-table transform.
    internal static (int[][] Partitions, BigInteger[,] Characters, LaurentPolynomial[,] X,
        LaurentPolynomial[] Sizes) Factorization(int n)
    {
        var weyl = CoxeterGroup.A(n - 1);
        var symmetric = new SymmetricCharacters();
        var partitions = symmetric.Partitions(n);
        var count = partitions.Length;
        var characters = new BigInteger[count, count];
        for (var i = 0; i < count; i++)
            for (var c = 0; c < count; c++)
                characters[i, c] = symmetric.Character(partitions[i], partitions[c]);

        var pairing = Pairing(weyl, partitions, characters);
        var dimensions = partitions.Select(p => p.Select((part, i) => i * part).Sum()).ToArray();
        // One local system per support, so Y is diagonal.
        var (x, y) = GreenKernel.Factor(pairing, dimensions, Enumerable.Range(0, count).ToArray());
        var sizes = Enumerable.Range(0, count).Select(i => y[i, i]).ToArray();

        return (partitions, characters, x, sizes);
    }

    internal static (int[][] Partitions, LaurentPolynomial[,] Values, LaurentPolynomial[] Sizes) Compute(int n)
    {
        var (partitions, characters, x, sizes) = Factorization(n);
        var values = GreenKernel.Transform(characters, x);
        return (partitions, values, sizes);
    }

    private static LaurentPolynomial[,] Pairing(CoxeterGroup weyl, int[][] partitions, BigInteger[,] characters)
    {
        var count = partitions.Length;
        var q = LaurentPolynomial.Variable;
        // GL has the central degree 1 in addition to the reflection degrees.
        var numerator = weyl.Degrees.Aggregate(q - 1, (p, d) => p * (q.Pow(d) - 1));
        var weighted = new LaurentPolynomial[count];
        for (var c = 0; c < count; c++)
        {
            var determinant = partitions[c].Aggregate(LaurentPolynomial.One,
                (p, part) => p * (q.Pow(part) - 1));
            var size = weyl.Order / SymmetricCharacters.Centralizer(partitions[c]);
            weighted[c] = numerator.DivideExact(determinant) * new Rational(size);
        }

        return GreenKernel.Pairing(characters, weighted, weyl.Order, weyl.PositiveRootCount);
    }
}
