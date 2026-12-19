namespace Chevie;

// Adapted from TsChevie's UnitaryClassCatalog.ts (MIT, see PROVENANCE.md).
/// <summary>A rational Jordan class of the full unitary isometry group GU(n, q).</summary>
/// <remarks>
/// Each name represents a nonzero eigenvalue of declared period d under x ↦ x^(−q).
/// A realization must satisfy <see cref="GUPrimary.FieldDegree"/>, <see cref="GUPrimary.NormToDegree"/>
/// and <see cref="OrbitConditions"/>. The polynomials depend only on degrees and partitions.
/// Check <see cref="ClassMultiplicity"/> for availability at a particular q before interpreting
/// <see cref="ClassSize"/>.
/// </remarks>
public sealed class GUJordanClass
{
    private readonly TypeAJordanData data;
    internal TypeAJordanData Data => data;

    /// <summary>The dimension of the Hermitian space over the field of order q².</summary>
    public int Dimension { get; }

    /// <summary>The named primary components in the order supplied.</summary>
    public IReadOnlyList<GUPrimary> Primary { get; }

    /// <summary>The unnamed type ordered by degree, multiplicity and then partition, retaining repetitions.</summary>
    public string TypeName => data.TypeName;

    /// <summary>True when every Jordan block has size one.</summary>
    public bool IsSemisimple => Primary.All(p => p.Partition[0] == 1);

    /// <summary>The full centralizer order, with unitary factors for odd periods and split factors for even periods.</summary>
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
    public GUJordanClass(int dimension, params GUPrimary[] primary)
    {
        (Primary, data) = TypeAJordanData.Create(dimension, primary, p => p.Data, unitary: true);
        Dimension = dimension;
    }

    /// <summary>
    /// Inequalities in primary input order. Apply ordinary q-Frobenius Power times to Right,
    /// then invert if Inverted is true. The result must differ from Left.
    /// </summary>
    /// <remarks>
    /// In the fields and norm domains declared by <see cref="GUPrimary"/>, these inequalities
    /// enforce exact periods and disjoint orbits under x ↦ x^(−q).
    /// </remarks>
    public IEnumerable<(string Left, string Right, int Power, bool Inverted)> OrbitConditions =>
        data.OrbitConditions.Select(c => (c.Left, c.Right, c.Power, c.Power % 2 != 0));
}
