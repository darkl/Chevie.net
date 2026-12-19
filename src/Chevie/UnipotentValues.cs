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

    /// <summary>Computes unipotent character values for split Sp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// Supply the positive even dimension of the natural space, twice the rank.
    /// Character rows include all positive odd defects. The entries are rational
    /// polynomials in q, including on classes with nontrivial component groups.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues Sp(int dimension) =>
        new(dimension, SymplecticFamily.SpOdd);

    /// <summary>Computes unipotent character values for split GSp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// Supply the positive even dimension of the natural space. The character labels
    /// agree with <see cref="Sp"/>. Columns and class sizes follow <see cref="GreenTable.GSp"/>,
    /// including rational classes that fuse under symplectic similitudes.
    /// Entries are exact polynomials in q with rational coefficients.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues GSp(int dimension) =>
        new(dimension, SymplecticFamily.GSpOdd);

    /// <summary>Computes unipotent character values for split Sp(dimension, q) in characteristic two.</summary>
    /// <remarks>
    /// Supply the positive even dimension of the natural space. All Springer series
    /// contribute to the restrictions. The columns match <see cref="GreenTable.SpCharacteristicTwo"/>.
    /// Entries and class sizes use the variable q.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues SpCharacteristicTwo(int dimension) =>
        new(dimension, SymplecticFamily.SpCharacteristicTwo);

    private UnipotentValues(int n, bool unitary) : base(n, unitary, TypeARows.Characters) { }
}
