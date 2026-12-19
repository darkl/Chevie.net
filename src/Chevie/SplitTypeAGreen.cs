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
        var (x, sizes) = Factor(pairing, dimensions);

        return (partitions, characters, x, sizes);
    }

    internal static (int[][] Partitions, LaurentPolynomial[,] Values, LaurentPolynomial[] Sizes) Compute(int n)
    {
        var (partitions, characters, x, sizes) = Factorization(n);
        var count = partitions.Length;
        // Transpose the Weyl character table to put torus cycle types on rows.
        var values = new LaurentPolynomial[count, count];
        for (var c = 0; c < count; c++)
            for (var j = 0; j < count; j++)
            {
                var sum = LaurentPolynomial.Zero;
                for (var i = 0; i < count; i++)
                    if (!characters[i, c].IsZero && !x[i, j].IsZero)
                        sum += new Rational(characters[i, c]) * x[i, j];
                values[c, j] = sum;
            }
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

        // M_ij = q^N / |W| times the class sum of chi_i chi_j times the graded regular value.
        var normalization = new LaurentPolynomial([new Rational(1, weyl.Order)], weyl.PositiveRootCount);
        var pairing = new LaurentPolynomial[count, count];
        for (var i = 0; i < count; i++)
            for (var j = 0; j <= i; j++)
            {
                var sum = LaurentPolynomial.Zero;
                for (var c = 0; c < count; c++)
                {
                    var weight = characters[i, c] * characters[j, c];
                    if (!weight.IsZero) sum += new Rational(weight) * weighted[c];
                }
                pairing[i, j] = pairing[j, i] = Integral(sum * normalization);
            }
        return pairing;
    }

    // Lusztig–Shoji: M = X diag(sizes) X^t. Split GL has one local system
    // per class, so Y is diagonal even within equal Springer dimensions.
    // Solve directly over exact polynomials, keeping both axes in caller order.
    private static (LaurentPolynomial[,] X, LaurentPolynomial[] Sizes) Factor(
        LaurentPolynomial[,] residual, int[] dimensions)
    {
        var count = dimensions.Length;
        var order = Enumerable.Range(0, count).OrderByDescending(i => dimensions[i]).ToArray();
        var x = new LaurentPolynomial[count, count];
        var sizes = new LaurentPolynomial[count];
        for (var step = 0; step < count; step++)
        {
            var k = order[step];
            var diagonal = LaurentPolynomial.Variable.Pow(dimensions[k]);
            sizes[k] = Integral(residual[k, k].DivideExact(diagonal * diagonal));
            var divisor = sizes[k] * diagonal;
            for (var row = 0; row < step; row++) x[order[row], k] = LaurentPolynomial.Zero;
            x[k, k] = diagonal;
            for (var row = step + 1; row < count; row++)
            {
                var i = order[row];
                x[i, k] = Integral(residual[i, k].DivideExact(divisor));
                if (dimensions[i] == dimensions[k] && !x[i, k].IsZero)
                    throw new ArithmeticException("Non-diagonal split type-A Springer block.");
            }

            // Remove this column's contribution from the remaining symmetric block.
            for (var row = step + 1; row < count; row++)
            {
                var i = order[row];
                if (x[i, k].IsZero) continue;
                var scaled = x[i, k] * sizes[k];
                for (var col = step + 1; col <= row; col++)
                {
                    var j = order[col];
                    if (!x[j, k].IsZero)
                        residual[j, i] = residual[i, j] = residual[i, j] - scaled * x[j, k];
                }
            }
        }
        return (x, sizes);
    }

    private static LaurentPolynomial Integral(LaurentPolynomial value)
    {
        if (value.Valuation < 0)
            throw new ArithmeticException("Negative exponent in split type-A factorization.");
        for (var i = value.Valuation; i <= value.Degree; i++)
            if (!value[i].IsInteger)
                throw new ArithmeticException("Nonintegral split type-A coefficient.");
        return value;
    }
}
