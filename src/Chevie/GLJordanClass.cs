namespace Chevie;

// Adapted from TsChevie's GL class and primary counting routines (MIT, see PROVENANCE.md).
/// <summary>A rational Jordan class of GL(n, q) with formal Frobenius orbit labels.</summary>
/// <remarks>
/// Each name represents a nonzero eigenvalue in the field of order q^d, where d is its
/// declared period under x ↦ x^q. A realization must satisfy <see cref="OrbitConditions"/>.
/// The polynomials depend only on degrees and partitions. Check <see cref="ClassMultiplicity"/>
/// for availability at a particular q before interpreting <see cref="ClassSize"/>.
/// </remarks>
public sealed class GLJordanClass
{
    private readonly TypeAJordanData data;
    internal TypeAJordanData Data => data;

    /// <summary>The dimension n over the base field.</summary>
    public int Dimension { get; }

    /// <summary>The named primary components in the order supplied.</summary>
    public IReadOnlyList<GLPrimary> Primary { get; }

    /// <summary>The unnamed type ordered by degree, multiplicity and then partition, retaining repetitions.</summary>
    public string TypeName => data.TypeName;

    /// <summary>The order of the centralizer of one representative, as a polynomial in q.</summary>
    public LaurentPolynomial CentralizerOrder => data.CentralizerOrder;

    /// <summary>The number of elements in one class, as a polynomial in q.</summary>
    public LaurentPolynomial ClassSize => data.ClassSize;

    /// <summary>The number of rational classes of this unnamed type, zero when there are too few orbits.</summary>
    public LaurentPolynomial ClassMultiplicity => data.ClassMultiplicity;

    /// <summary>Copies the named components and validates their total dimension.</summary>
    /// <param name="dimension">The positive sum of degree times multiplicity over the components.</param>
    /// <param name="primary">One component per orbit, with distinct names even when the partitions agree.</param>
    /// <remarks>
    /// The constructor checks names and weighted sizes. The actual orbit periods and
    /// disjointness remain conditions on any choice of eigenvalues. See <see cref="OrbitConditions"/>.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The component array or an entry is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is nonpositive.</exception>
    /// <exception cref="ArgumentException">A name repeats or the components do not fill the dimension.</exception>
    public GLJordanClass(int dimension, params GLPrimary[] primary)
    {
        (Primary, data) = TypeAJordanData.Create(dimension, primary, p => p.Data, unitary: false);
        Dimension = dimension;
    }

    /// <summary>
    /// Inequalities Left ≠ F^Power(Right) for F(x) = x^q, in primary input order.
    /// Within the declared extension fields these enforce exact periods and disjoint orbits.
    /// </summary>
    public IEnumerable<(string Left, string Right, int Power)> OrbitConditions => data.OrbitConditions;
}
