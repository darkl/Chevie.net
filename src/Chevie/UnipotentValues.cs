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
    public static UnipotentValues GL(int n) => new(n, unitary: false);

    /// <summary>Computes unipotent character restrictions for the unitary isometry group GU(n, q).</summary>
    /// <remarks>
    /// The natural Hermitian space has dimension n over the field of order q². Rows retain
    /// their partition order and display the relative Weyl character and cuspidal series.
    /// Columns index Jordan types, with the identity first. GU(1) and GU(2) retain the
    /// split conventions. In higher dimensions each row has its own Ennola sign.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static UnipotentValues GU(int n) => new(n, unitary: true);

    private UnipotentValues(int n, bool unitary) : base(n, unitary, TypeARows.Characters) { }
}
