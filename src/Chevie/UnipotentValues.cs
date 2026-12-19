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

    /// <summary>Computes unipotent character restrictions for the unitary isometry group GU(n, q).</summary>
    /// <remarks>
    /// The natural Hermitian space has dimension n over the field of order q². Rows retain
    /// their partition order and display the relative Weyl character and cuspidal series.
    /// Columns index Jordan types, with the identity first. GU(1) and GU(2) retain the
    /// split conventions. In higher dimensions each row has its own Ennola sign.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static UnipotentValues GU(int n)
    {
        if (n <= 2) return GL(n);

        var (partitions, _, x, sizes) = SplitTypeAGreen.Factorization(n);
        UnitaryTypeA.ApplyEnnola(x, sizes);
        // The highest exponent A of the character degree is unchanged by q → −q.
        // The sign (-1)^A applies to the entire row, including off-identity values.
        for (var i = 0; i < partitions.Length; i++)
            if (x[i, 0].Degree % 2 != 0)
                for (var j = 0; j < partitions.Length; j++)
                    x[i, j] = -x[i, j];

        return new(partitions, x, sizes, SymmetricCharacters.PartitionName, UnitaryTypeA.CharacterName);
    }

    private UnipotentValues(int[][] partitions, LaurentPolynomial[,] values, LaurentPolynomial[] sizes,
        Func<int[], string>? className = null, Func<int[], string>? rowName = null)
        : base(partitions, values, sizes, className, rowName) { }
}
