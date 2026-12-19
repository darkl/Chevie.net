namespace Chevie;

/// <summary>Irreducible unipotent character values restricted to unipotent classes.</summary>
public sealed class UnipotentValues : UnipotentClassTable
{
    /// <summary>Computes the symbolic unipotent character values of split GL(n, q).</summary>
    /// <remarks>
    /// The argument is the natural dimension. Rows index characters by partitions of n,
    /// with Steinberg first and the trivial character last. Columns index Jordan types
    /// in the same order, so column zero gives the character degrees. GL(1) has a single
    /// value 1. Use <see cref="LaurentPolynomial.Evaluate"/> to specialize q.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static UnipotentValues GL(int n)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 1);
        if (n == 1) return new([[]], new LaurentPolynomial[,] { { 1 } }, [1]);

        var (partitions, _, x, sizes) = SplitTypeAGreen.Factorization(n);
        return new(partitions, x, sizes);
    }

    private UnipotentValues(int[][] partitions, LaurentPolynomial[,] values, LaurentPolynomial[] sizes)
        : base(partitions, values, sizes) { }
}
