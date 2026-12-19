using System.Globalization;

namespace Chevie;

/// <summary>An immutable table of ordinary Green functions in the indeterminate q.</summary>
public sealed class GreenTable : UnipotentClassTable
{
    /// <summary>Computes the split general linear Green table for GL(n, q) in natural dimension n.</summary>
    /// <remarks>
    /// The Weyl group has type A of rank n - 1. The full square table grows with the number
    /// of partitions of n. Use <see cref="LaurentPolynomial.Evaluate"/> to specialize an entry.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static GreenTable GL(int n)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
        if (n == 1) return new([[]], new LaurentPolynomial[,] { { 1 } }, [1]);

        var (partitions, values, sizes) = SplitTypeAGreen.Compute(n);
        return new(partitions, values, sizes);
    }

    /// <summary>Computes Green functions for the unitary isometry group GU(n, q) in dimension n.</summary>
    /// <remarks>
    /// The Hermitian space is over the field of order q². GU(1) uses the torus convention.
    /// GU(2) retains the split ordering and signs because its A1 diagram action is trivial.
    /// In higher dimensions the Ennola substitution q → −q applies to both Green functions
    /// and class sizes. Torus labels remain compact even for multi-digit parts.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static GreenTable GU(int n)
    {
        if (n <= 2) return GL(n);

        var (partitions, values, sizes) = SplitTypeAGreen.Compute(n);
        var minusQ = -LaurentPolynomial.Variable;
        for (var j = 0; j < sizes.Length; j++)
        {
            sizes[j] = sizes[j].Substitute(minusQ);
            for (var i = 0; i < partitions.Length; i++)
                values[i, j] = values[i, j].Substitute(minusQ);
        }
        return new(partitions, values, sizes, UnitaryClassName);
    }

    private static string UnitaryClassName(int[] parts) => parts[0] < 10 ? CompactName(parts) :
        "(" + string.Join(",", parts.Select(i => i.ToString(CultureInfo.InvariantCulture))) + ")";

    private GreenTable(int[][] partitions, LaurentPolynomial[,] values, LaurentPolynomial[] sizes,
        Func<int[], string>? className = null) : base(partitions, values, sizes, className) { }
}
