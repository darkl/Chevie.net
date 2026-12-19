namespace Chevie;

/// <summary>Unipotent character tables on unipotent classes and evaluation on supplied GL, GU and Sp classes.</summary>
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

    /// <summary>Computes all unipotent irreducible character values on one supplied GL(n, q) class.</summary>
    /// <param name="label">A rational Jordan class with named Frobenius orbits.</param>
    /// <returns>One column of polynomials in q in the row order of <see cref="GL(int)"/>.</returns>
    /// <remarks>
    /// Semisimple and mixed classes are allowed. The trivial torus character makes the values
    /// independent of the orbit names. The declared periods and distinctness conditions still
    /// apply when realizing the class over a finite field.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class label is null.</exception>
    public static GLUnipotentColumn GLOnClass(GLJordanClass label) => new(label);

    /// <summary>Computes unipotent character restrictions for the unitary isometry group GU(n, q).</summary>
    /// <remarks>
    /// The natural Hermitian space has dimension n over the field of order q². Rows retain
    /// their partition order and display the relative Weyl character and cuspidal series.
    /// Columns index Jordan types, with the identity first. GU(1) and GU(2) retain the
    /// split conventions. In higher dimensions each row has its own Ennola sign.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is less than one.</exception>
    public static UnipotentValues GU(int n) => new(n, unitary: true);

    /// <summary>Computes all unipotent irreducible character values on one supplied GU(n, q) class.</summary>
    /// <param name="label">A Jordan class with formal orbits under x ↦ x^(−q) in the full unitary isometry group.</param>
    /// <returns>One column of exact polynomials in q, in the row order of <see cref="GU(int)"/>.</returns>
    /// <remarks>
    /// For a primary of period d, the local Green factor uses the unitary group for odd d
    /// and the split general linear group for even d, with field parameter q^d.
    /// The torus character is trivial. Realization at a specific q still requires the declared
    /// fields, norm conditions and <see cref="GUJordanClass.OrbitConditions"/>.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class label is null.</exception>
    public static GUUnipotentColumn GUOnClass(GUJordanClass label) => new(label);

    /// <summary>Computes unipotent character values for split Sp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// Character rows include all positive odd defects. Columns match <see cref="GreenTable.Sp"/>.
    /// Evaluate entries and class sizes at q. The all-ones Jordan partition gives the
    /// character degrees, and its column index depends on the dimension.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues Sp(int dimension) =>
        new(dimension, BCFamily.SpOdd);

    /// <summary>Computes every unipotent irreducible character value on one Sp(2n, q) class for odd q.</summary>
    /// <param name="label">A rational Jordan profile with component labels at the eigenvalues +1 and −1.</param>
    /// <returns>Exact polynomials in q in the row order of <see cref="Sp(int)"/>.</returns>
    /// <remarks>
    /// Semisimple and mixed profiles are allowed. When both self-dual spaces occur, the
    /// calculation includes nonuniform contributions from paired local Springer series.
    /// Check <see cref="SpJordanClass.ClassMultiplicity"/> for availability at a particular q.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class label is null.</exception>
    public static SpUnipotentColumn SpOnClass(SpJordanClass label) => new(label);

    /// <summary>Computes unipotent character values for split GSp(dimension, q) in odd characteristic.</summary>
    /// <remarks>
    /// The character labels agree with <see cref="Sp"/>.
    /// Columns and class sizes follow <see cref="GreenTable.GSp"/>,
    /// including rational classes that fuse under symplectic similitudes.
    /// Entries are exact polynomials in q with rational coefficients.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues GSp(int dimension) =>
        new(dimension, BCFamily.GSpOdd);

    /// <summary>Computes unipotent character values for the split adjoint PSp datum in odd characteristic.</summary>
    /// <remarks>
    /// As in <see cref="GreenTable.PSp"/>, columns index unipotent classes of the full
    /// rational group PGSp(dimension, q). The index-two image Sp(dimension, q)/{±I}
    /// can have more classes and is outside the scope of this table.
    /// Unipotent characters of <see cref="GSp"/> are trivial on scalar matrices,
    /// so their values descend unchanged to PGSp. Evaluate entries and class sizes at q.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the covering symplectic space, twice the rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues PSp(int dimension) => GSp(dimension);

    /// <summary>Computes unipotent character values for split Sp(dimension, q) in characteristic two.</summary>
    /// <remarks>
    /// All Springer series contribute. Columns match <see cref="GreenTable.SpCharacteristicTwo"/>.
    /// Use <see cref="SymplecticUnipotentValues.EpsilonZeroParts"/> to identify marked
    /// Jordan blocks. Evaluate entries and class sizes at a power of two.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues SpCharacteristicTwo(int dimension) =>
        new(dimension, BCFamily.SpCharacteristicTwo);

    /// <summary>Computes unipotent character values for split GSp(dimension, q) in characteristic two.</summary>
    /// <remarks>
    /// The rational classes and epsilon markings match <see cref="GreenTable.GSpCharacteristicTwo"/>.
    /// All Springer series contribute with the same symbol order and family Fourier transform
    /// as <see cref="SpCharacteristicTwo"/>. Evaluate entries and class sizes at a power of two.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the natural space, twice the symplectic rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues GSpCharacteristicTwo(int dimension) =>
        SpCharacteristicTwo(dimension);

    /// <summary>Computes unipotent character values for the split adjoint PSp datum in characteristic two.</summary>
    /// <remarks>
    /// For even q the central isogeny identifies Sp(dimension, q) with PGSp(dimension, q).
    /// Character symbols and values agree with <see cref="SpCharacteristicTwo"/>.
    /// Rational classes, epsilon markings and class sizes follow <see cref="GreenTable.PSpCharacteristicTwo"/>.
    /// Evaluate entries and class sizes at a power of two.
    /// </remarks>
    /// <param name="dimension">Positive even dimension of the covering symplectic space, twice the rank.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is not positive and even.</exception>
    public static SymplecticUnipotentValues PSpCharacteristicTwo(int dimension) =>
        SpCharacteristicTwo(dimension);

    /// <summary>Computes unipotent character values on unipotent classes of split Spin(2n + 1, q) for odd q.</summary>
    /// <remarks>
    /// Character rows follow <see cref="SO"/>. Columns and class sizes follow <see cref="GreenTable.Spin"/>.
    /// Spin(3) has the Steinberg and trivial characters in that order. In higher ranks all
    /// odd-defect symbols occur, with equal values on the two central lifts of a class.
    /// For Spin(5) the character <c>(0,1,2|)</c> takes (q − q²)/2 on both <c>221(1)</c> and <c>221(z)</c>.
    /// Evaluate entries and class sizes at an odd prime power q.
    /// </remarks>
    /// <param name="dimension">Odd dimension 2n + 1 of the underlying quadratic space.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is even or less than three.</exception>
    public static SpinUnipotentValues Spin(int dimension) => new(dimension);

    /// <summary>Computes unipotent character values of split SO(dimension, q) for odd dimension and odd q.</summary>
    /// <remarks>
    /// Columns and class sizes follow <see cref="GreenTable.SO"/>. Rows include all positive
    /// odd defects. SO(3) uses the type A₁ labels 11 and 2 with the Steinberg row first.
    /// Evaluate the exact polynomials at an odd prime power q.
    /// </remarks>
    /// <param name="dimension">Dimension 2n + 1 of the orthogonal space, with n at least one.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is even or less than three.</exception>
    public static OddOrthogonalUnipotentValues SO(int dimension) => new(dimension, BCFamily.SOOdd);

    /// <summary>Computes unipotent character values on unipotent classes of split SO(2n + 1, q) in characteristic two.</summary>
    /// <remarks>
    /// The symplectic polar quotient identifies the rational group with Sp(2n, q).
    /// All Springer series contribute. Rows agree with <see cref="SpCharacteristicTwo"/>
    /// in dimension 2n, including the Steinberg-first order for SO(3).
    /// Columns, epsilon markings and sizes match <see cref="GreenTable.SOCharacteristicTwo"/>.
    /// The partitions in <see cref="OddOrthogonalUnipotentValues.ColumnPartitions"/> sum to 2n,
    /// the dimension after quotienting by the radical line.
    /// Evaluate the polynomials at a power of two.
    /// </remarks>
    /// <param name="dimension">Odd dimension 2n + 1 of the quadratic space, with n at least one.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is even or less than three.</exception>
    public static OddOrthogonalUnipotentValues SOCharacteristicTwo(int dimension) =>
        new(dimension, BCFamily.SOCharacteristicTwo);

    /// <summary>Computes unipotent character values on unipotent classes of split SO⁺(2n, q) for odd q.</summary>
    /// <remarks>
    /// Columns and class sizes match <see cref="GreenTable.SOPlus"/>. Equal-row symbols have
    /// two constituents, distinguished by <see cref="EvenOrthogonalUnipotentValues.RowDegeneracies"/>.
    /// Dimensions four and six use A₁ × A₁ and A₃ labels respectively.
    /// Evaluate entries and class sizes at an odd prime power q.
    /// </remarks>
    /// <param name="dimension">The even dimension 2n of the natural quadratic space.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is odd or less than four.</exception>
    public static EvenOrthogonalUnipotentValues SOPlus(int dimension) => new(dimension, BCFamily.SOPlus);

    /// <summary>Computes unipotent character values on unipotent classes of split SO⁺(2n, q) in characteristic two.</summary>
    /// <remarks>
    /// All Springer series contribute. Columns, epsilon markings and class sizes match
    /// <see cref="GreenTable.SOPlusCharacteristicTwo"/>. Equal-row symbols have two
    /// constituents distinguished by <see cref="EvenOrthogonalUnipotentValues.RowDegeneracies"/>.
    /// Select split class columns by their + and − labels. The correspondence between those
    /// signs and the two row indices depends on the rank.
    /// SO⁺(4) uses product labels and SO⁺(6) uses A₃ partitions of four.
    /// Evaluate entries and class sizes at a power of two.
    /// </remarks>
    /// <param name="dimension">Even dimension 2n of the quadratic space, with n at least two.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is odd or less than four.</exception>
    public static EvenOrthogonalUnipotentValues SOPlusCharacteristicTwo(int dimension) =>
        new(dimension, BCFamily.SOPlusCharacteristicTwo);

    /// <summary>Computes unipotent character values on unipotent classes of nonsplit SO⁻(2n, q) for odd q.</summary>
    /// <remarks>
    /// The rational classes and sizes match <see cref="GreenTable.SOMinus"/>.
    /// SO⁻(4) uses A₁ labels and SO⁻(6) uses unitary A₃ labels. Higher ranks
    /// use symbols of defect two modulo four. Evaluate entries at an odd prime power q.
    /// </remarks>
    /// <param name="dimension">The even dimension 2n of the natural quadratic space.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is odd or less than four.</exception>
    public static EvenOrthogonalUnipotentValues SOMinus(int dimension) => new(dimension, BCFamily.SOMinus);

    private UnipotentValues(int n, bool unitary) : base(n, unitary, TypeARows.Characters) { }
}
