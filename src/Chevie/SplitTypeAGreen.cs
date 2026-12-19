using System.Numerics;

namespace Chevie;

internal enum TypeARows { TorusTypes, Characters }

// Split type-A conventions from TsChevie, Chevie.jl and GenLinearAlgebra.jl.
// Copyright (c) 2026 Elad Zelingher and (c) 2025 Jean Michel and contributors.
// MIT licenses and file references are listed in PROVENANCE.md.
internal static class SplitTypeAGreen
{
    internal static (int[][] Partitions, LaurentPolynomial[,] Values, LaurentPolynomial[] Sizes)
        Compute(int n, TypeARows rows)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
        if (n == 1) return ([[]], new LaurentPolynomial[,] { { 1 } }, [1]);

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

        // X contains the character restrictions. Only torus rows require the Weyl transform.
        var values = rows == TypeARows.TorusTypes ? GreenKernel.Transform(characters, x) : x;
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
