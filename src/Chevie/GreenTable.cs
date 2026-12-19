namespace Chevie;

/// <summary>Ordinary Green functions for GL and GU, with factories for generalized Sp and GSp tables.</summary>
/// <remarks>
/// GL and GU return polynomials in q. For split Sp in odd characteristic,
/// <see cref="Sp"/> returns a <see cref="SymplecticGreenTable"/> in v = √q.
/// <see cref="SpCharacteristicTwo"/> uses the characteristic-two classes and powers of q.
/// </remarks>
public sealed class GreenTable : UnipotentClassTable
{
    /// <summary>Computes the split general linear Green table for GL(n, q) in natural dimension n.</summary>
    /// <remarks>
    /// The Weyl group has type A of rank n - 1. The full square table grows with the number
    /// of partitions of n. Use <see cref="LaurentPolynomial.Evaluate"/> to specialize an entry.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static GreenTable GL(int n) => new(n, unitary: false);

    /// <summary>Computes Green functions for the unitary isometry group GU(n, q) in dimension n.</summary>
    /// <remarks>
    /// The Hermitian space is over the field of order q². GU(1) uses the torus convention.
    /// GU(2) retains the split ordering and signs because its A1 diagram action is trivial.
    /// In higher dimensions the Ennola substitution q → −q applies to both Green functions
    /// and class sizes. Torus labels remain compact even for multi-digit parts.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static GreenTable GU(int n) => new(n, unitary: true);

    /// <summary>Computes the generalized Green table for split Sp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// Supply the even dimension of the natural space, twice the rank. Entries are exact
    /// polynomials in v = √q. Class sizes use q. All generalized Springer series are included.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticGreenTable Sp(int dimension) => new(dimension);

    /// <summary>Computes the generalized Green table for split Sp(dimension, q) in characteristic two.</summary>
    /// <remarks>
    /// The argument is the even natural dimension, twice the rank. Entries and class sizes
    /// are polynomials in q. Parentheses around Jordan blocks mark epsilon-zero parts.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static CharacteristicTwoSymplecticGreenTable SpCharacteristicTwo(int dimension) => new(dimension);

    /// <summary>Computes the generalized Green table for split GSp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// Supply the positive even dimension of the natural space. Symplectic similitudes
    /// have connected center, so only Springer series trivial on the Sp center occur.
    /// Entries and rational class sizes are polynomials in q.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static GSpGreenTable GSp(int dimension) => new(dimension);

    private GreenTable(int n, bool unitary) : base(n, unitary, TypeARows.TorusTypes) { }
}
