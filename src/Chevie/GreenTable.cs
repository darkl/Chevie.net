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
        UnitaryTypeA.ApplyEnnola(values, sizes);
        return new(partitions, values, sizes, SymmetricCharacters.PartitionName);
    }

    /// <summary>Computes the generalized Green table for split Sp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// Supply the even dimension of the natural space, twice the rank. Entries are exact
    /// polynomials in v = √q. Class sizes use q. All generalized Springer series are included.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticGreenTable Sp(int dimension)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 2);
        if (dimension % 2 != 0)
            throw new ArgumentOutOfRangeException(nameof(dimension), "A symplectic space has even dimension.");
        return new SymplecticGreenTable(dimension / 2);
    }

    private GreenTable(int[][] partitions, LaurentPolynomial[,] values, LaurentPolynomial[] sizes,
        Func<int[], string>? className = null) : base(partitions, values, sizes, className) { }
}
