namespace Chevie;

/// <summary>Ordinary Green functions for GL and GU, with factories for generalized tables of types B, C and D.</summary>
/// <remarks>
/// GL, GU and SO return polynomials in q. In odd characteristic,
/// <see cref="Sp"/> and <see cref="Spin"/> return Green entries in v = √q.
/// For odd q, <see cref="GSp"/> and <see cref="PSp"/> share the rational unipotent
/// classes of GSp and PGSp. In characteristic two all three symplectic factories
/// use the classes of <see cref="SpCharacteristicTwo"/>. These tables use powers of q.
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
    /// All generalized Springer series are included. To specialize an entry at q = 9,
    /// use <c>table[i, j].InV.Evaluate(3)</c>. Class sizes take q directly.
    /// Column indices match <see cref="UnipotentValues.Sp"/>.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticGreenTable Sp(int dimension) => new(dimension);

    /// <summary>Computes the generalized Green table for split Sp(dimension, q) in characteristic two.</summary>
    /// <remarks>
    /// Entries and class sizes use q. Parentheses around Jordan blocks mark epsilon-zero
    /// parts. Use <see cref="CharacteristicTwoSymplecticGreenTable.EpsilonZeroParts"/>
    /// to distinguish marked partitions in the columns shared with <see cref="UnipotentValues.SpCharacteristicTwo"/>.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static CharacteristicTwoSymplecticGreenTable SpCharacteristicTwo(int dimension) => new(dimension);

    /// <summary>Computes the generalized Green table for split GSp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// Symplectic similitudes have connected center, so only Springer series trivial on
    /// the Sp center occur. Columns follow the fused classes of <see cref="UnipotentValues.GSp"/>.
    /// Entries and rational class sizes are polynomials in q.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static GSpGreenTable GSp(int dimension) => new(dimension);

    /// <summary>Computes the Green table of the split adjoint PSp root datum in odd characteristic.</summary>
    /// <remarks>
    /// This follows TsChevie's <c>rootdatum("psp", dimension)</c>. Its full rational points
    /// form PGSp(dimension, q). The finite image Sp(dimension, q)/{±I} has index two
    /// and can distinguish classes that fuse here. Quotienting <see cref="GSp"/> by
    /// its scalar torus preserves the Green values, rational class order and class sizes.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the covering symplectic space, twice the rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static GSpGreenTable PSp(int dimension) => GSp(dimension);

    /// <summary>Computes the generalized Green table for split GSp(dimension, q) in characteristic two.</summary>
    /// <remarks>
    /// Every multiplier over a finite field of even order has a unique square root. Each similitude is
    /// therefore a scalar times an isometry, so conjugation preserves the rational
    /// Sp classes. The Springer series and epsilon markings agree with
    /// <see cref="SpCharacteristicTwo"/>. Evaluate entries and class sizes at a power of two.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static CharacteristicTwoSymplecticGreenTable GSpCharacteristicTwo(int dimension) =>
        SpCharacteristicTwo(dimension);

    /// <summary>Computes the generalized Green table of the split adjoint PSp datum in characteristic two.</summary>
    /// <remarks>
    /// The rational group is PGSp(dimension, q). For even q the central isogeny from Sp
    /// induces an isomorphism on rational points. All Springer series, epsilon markings
    /// and rational classes agree with <see cref="SpCharacteristicTwo"/>.
    /// Evaluate Green entries and class sizes at a power of two.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the covering symplectic space, twice the rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static CharacteristicTwoSymplecticGreenTable PSpCharacteristicTwo(int dimension) =>
        SpCharacteristicTwo(dimension);

    /// <summary>Computes the generalized Green table of split Spin(2n + 1, q) for odd q.</summary>
    /// <remarks>
    /// Includes both the series inflated from SO and the series on which the covering
    /// involution acts by −1. Spin(3) uses the simply connected A₁ labels of Sp(2).
    /// The class order matches <see cref="UnipotentValues.Spin"/>. At q = 9 use
    /// <c>table[i, j].InV.Evaluate(3)</c> for a Green value and <c>table.ClassSizes[j].Evaluate(9)</c>
    /// for the class size.
    /// </remarks>
    /// <param name="dimension">Odd dimension 2n + 1 of the underlying quadratic space.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is even or less than three.</exception>
    public static SpinGreenTable Spin(int dimension) => new(dimension);

    /// <summary>Computes the generalized Green table of split SO(dimension, q) for odd dimension and odd q.</summary>
    /// <remarks>
    /// Rows index signed cycle types in relative Weyl groups. Columns index rational
    /// unipotent classes, including distinct forms of a single Jordan partition.
    /// SO(3) follows the type A₁ convention on both axes. Evaluate entries and class sizes at q.
    /// </remarks>
    /// <param name="dimension">Dimension 2n + 1 of the orthogonal space, with n at least one.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is even or less than three.</exception>
    public static OddOrthogonalGreenTable SO(int dimension) => new(dimension, BCFamily.SOOdd);

    /// <summary>Computes the generalized Green table of split SO(2n + 1, q) in characteristic two.</summary>
    /// <remarks>
    /// The polar quotient identifies the rational group with Sp(2n, q). Class partitions,
    /// epsilon markings, sizes and Green entries agree with <see cref="SpCharacteristicTwo"/>
    /// in dimension 2n. Relative Weyl classes retain type B labels from rank two.
    /// SO(3) uses type A₁ labels on both axes. In SO(5), the classes <c>22</c> and <c>(22)</c>
    /// have the same partition. Only the second has a 2 in <see cref="OddOrthogonalGreenTable.EpsilonZeroParts"/>.
    /// Evaluate the polynomials at a power of two.
    /// </remarks>
    /// <param name="dimension">Odd dimension 2n + 1 of the quadratic space, with n at least one.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is even or less than three.</exception>
    public static OddOrthogonalGreenTable SOCharacteristicTwo(int dimension) =>
        new(dimension, BCFamily.SOCharacteristicTwo);

    /// <summary>Compute generalized Green functions for split SO⁺(2n, q) in odd characteristic.</summary>
    /// <remarks>
    /// Entries and rational class sizes are polynomials in q. The two split Weyl classes
    /// are indexed by <see cref="EvenOrthogonalGreenTable.RowDegeneracies"/>.
    /// Very-even Jordan partitions have separate + and − columns in ranks at least four.
    /// Dimensions four and six use the A₁ × A₁ and A₃ conventions respectively.
    /// </remarks>
    /// <param name="dimension">The even dimension 2n of the natural quadratic space.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is odd or less than four.</exception>
    public static EvenOrthogonalGreenTable SOPlus(int dimension) => new(dimension, BCFamily.SOPlus);

    /// <summary>Computes generalized Green functions for split SO⁺(2n, q) in characteristic two.</summary>
    /// <remarks>
    /// Columns distinguish epsilon-zero blocks, split geometric pairs and rational component classes.
    /// For example, in SO⁺(8) the columns <c>(44)+</c> and <c>(44)-</c> have the same
    /// <see cref="EvenOrthogonalGreenTable.EpsilonZeroParts"/> but distinct geometric indices
    /// in <see cref="EvenOrthogonalGreenTable.Classes"/>.
    /// SO⁺(4) uses product labels and SO⁺(6) uses A₃ partitions of four.
    /// Evaluate entries and class sizes at a power of two.
    /// </remarks>
    /// <param name="dimension">Even dimension 2n of the quadratic space, with n at least two.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is odd or less than four.</exception>
    public static EvenOrthogonalGreenTable SOPlusCharacteristicTwo(int dimension) =>
        new(dimension, BCFamily.SOPlusCharacteristicTwo);

    /// <summary>Computes generalized Green functions for nonsplit SO⁻(2n, q) in odd characteristic.</summary>
    /// <remarks>
    /// Principal rows in ranks at least four use signed cycles with an odd number of negative cycles.
    /// Frobenius exchanges the two geometric classes for each very-even partition, so neither occurs.
    /// SO⁻(4) uses the exchanged A₁ factors and SO⁻(6) uses unitary A₃ labels.
    /// Evaluate entries and class sizes at an odd prime power q.
    /// </remarks>
    /// <param name="dimension">The even dimension 2n of the natural quadratic space.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is odd or less than four.</exception>
    public static EvenOrthogonalGreenTable SOMinus(int dimension) => new(dimension, BCFamily.SOMinus);

    private GreenTable(int n, bool unitary) : base(n, unitary, TypeARows.TorusTypes) { }
}
