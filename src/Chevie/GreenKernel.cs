using System.Numerics;

namespace Chevie;

// Lusztig–Shoji normalization follows TsChevie GreenKernel.ts, Chevie.jl
// and GenLinearAlgebra.jl (MIT, see PROVENANCE.md).
internal static class GreenKernel
{
    internal static LaurentPolynomial[,] Transform(BigInteger[,] characters, LaurentPolynomial[,] x)
    {
        var count = characters.GetLength(0);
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
        return values;
    }

    internal static LaurentPolynomial[,] Pairing(BigInteger[,] characters, LaurentPolynomial[] weighted,
        BigInteger order, int exponent)
    {
        var count = weighted.Length;
        // M_ij = q^exponent / |W| times the class sum of chi_i chi_j times the graded regular value.
        var normalization = new LaurentPolynomial([new Rational(1, order)], exponent);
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

    // M = X Y X^t. Equal-dimensional diagonal blocks of X are q^b I.
    // For these families Y couples only systems on the same support, so
    // solve each such block together, keeping the caller's original indices.
    internal static (LaurentPolynomial[,] X, LaurentPolynomial[,] Y) Factor(
        LaurentPolynomial[,] residual, int[] dimensions, int[] supports)
    {
        var count = dimensions.Length;
        var order = Enumerable.Range(0, count).OrderByDescending(i => dimensions[i])
            .ThenBy(i => supports[i]).ToArray();
        var x = new LaurentPolynomial[count, count];
        var y = new LaurentPolynomial[count, count];
        for (var i = 0; i < count; i++)
            for (var j = 0; j < count; j++)
                x[i, j] = y[i, j] = LaurentPolynomial.Zero;

        for (var start = 0; start < count;)
        {
            var k = order[start];
            var end = start + 1;
            while (end < count && supports[order[end]] == supports[k]) end++;
            var width = end - start;
            var scale = LaurentPolynomial.Variable.Pow(dimensions[k]);
            var square = scale * scale;
            var block = new LaurentPolynomial[width, width];
            var rhs = new LaurentPolynomial[width, count - end];

            for (var a = 0; a < width; a++)
            {
                var i = order[start + a];
                x[i, i] = scale;
                for (var b = 0; b < width; b++)
                {
                    var j = order[start + b];
                    block[a, b] = y[i, j] = Integral(residual[i, j].DivideExact(square));
                }
                for (var b = end; b < count; b++)
                {
                    var j = order[b];
                    if (dimensions[i] == dimensions[j] && !residual[i, j].IsZero)
                        throw new ArithmeticException("Distinct equal-dimensional supports must be orthogonal.");
                    rhs[a, b - end] = residual[i, j].DivideExact(scale);
                }
            }

            // On the remaining rows B = Y_block X_remaining^t. Subtract
            // X_remaining B from the symmetric residual after solving.
            var solved = Solve(block, (LaurentPolynomial[,])rhs.Clone());
            for (var row = end; row < count; row++)
            {
                var i = order[row];
                for (var a = 0; a < width; a++)
                {
                    var value = x[i, order[start + a]] = Integral(solved[a, row - end]);
                    if (value.IsZero) continue;
                    for (var col = end; col <= row; col++)
                    {
                        var j = order[col];
                        var weight = rhs[a, col - end];
                        if (!weight.IsZero)
                            residual[j, i] = residual[i, j] = residual[i, j] - value * weight;
                    }
                }
            }
            start = end;
        }
        return (x, y);
    }

    // Fraction-free elimination with all right-hand sides. The diagonal
    // blocks are Gram matrices with nonsingular leading principal minors.
    private static LaurentPolynomial[,] Solve(LaurentPolynomial[,] a, LaurentPolynomial[,] rhs)
    {
        var n = a.GetLength(0);
        var columns = rhs.GetLength(1);
        var previous = LaurentPolynomial.One;
        for (var k = 0; k < n - 1; k++)
        {
            var pivot = a[k, k];
            for (var i = k + 1; i < n; i++)
            {
                for (var j = k + 1; j < n; j++)
                    a[i, j] = (pivot * a[i, j] - a[i, k] * a[k, j]).DivideExact(previous);
                for (var j = 0; j < columns; j++)
                    rhs[i, j] = (pivot * rhs[i, j] - a[i, k] * rhs[k, j]).DivideExact(previous);
            }
            previous = pivot;
        }
        for (var i = n - 1; i >= 0; i--)
            for (var j = 0; j < columns; j++)
            {
                var value = rhs[i, j];
                for (var k = i + 1; k < n; k++) value -= a[i, k] * rhs[k, j];
                rhs[i, j] = value.DivideExact(a[i, i]);
            }
        return rhs;
    }

    private static LaurentPolynomial Integral(LaurentPolynomial value)
    {
        if (value.Valuation < 0)
            throw new ArithmeticException("Negative exponent in the Green factorization.");
        for (var i = value.Valuation; i <= value.Degree; i++)
            if (!value[i].IsInteger)
                throw new ArithmeticException("Nonintegral Green factor coefficient.");
        return value;
    }
}
