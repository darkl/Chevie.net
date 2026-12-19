using System.Numerics;

namespace Chevie;

// Adapted from TsChevie's GL class and primary counting routines (MIT, see PROVENANCE.md).
/// <summary>A rational Jordan class of GL(n, q) with formal Frobenius orbit labels.</summary>
/// <remarks>
/// Each name represents a nonzero eigenvalue. Specializing the names over a field requires
/// the declared periods and the inequalities in <see cref="OrbitConditions"/>. The class
/// polynomials depend only on the degrees and partitions and are computed on first use.
/// </remarks>
public sealed class GLJordanClass
{
    private readonly Lazy<LaurentPolynomial> centralizerOrder;
    private readonly Lazy<LaurentPolynomial> classSize;
    private readonly Lazy<LaurentPolynomial> classMultiplicity;

    /// <summary>The dimension n over the base field.</summary>
    public int Dimension { get; }

    /// <summary>The named primary components in the order supplied.</summary>
    public IReadOnlyList<GLPrimary> Primary { get; }

    /// <summary>The unnamed type ordered by degree, multiplicity and then partition, retaining repetitions.</summary>
    public string TypeName { get; }

    /// <summary>The order of the centralizer of one representative, as a polynomial in q.</summary>
    public LaurentPolynomial CentralizerOrder => centralizerOrder.Value;

    /// <summary>The number of elements in one class, as a polynomial in q.</summary>
    public LaurentPolynomial ClassSize => classSize.Value;

    /// <summary>The number of rational classes of this unnamed type, zero when there are too few orbits.</summary>
    public LaurentPolynomial ClassMultiplicity => classMultiplicity.Value;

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
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 1);
        ArgumentNullException.ThrowIfNull(primary);
        Dimension = dimension;
        Primary = GLOrbitLabels.Snapshot(primary, dimension, p => (p.Orbit, p.Degree, p.Multiplicity),
            nameof(primary), "Each orbit must have a distinct name.",
            "The primary components must account for the full dimension.");
        var type = Primary.Order(Comparer<GLPrimary>.Create(GLPrimary.CompareType)).ToArray();
        TypeName = string.Join(" | ", type.Select(p => p.TypeLabel));
        centralizerOrder = new(ComputeCentralizer);
        classSize = new(() => GroupOrder(Dimension).DivideExact(CentralizerOrder));
        classMultiplicity = new(() => CountClasses(type));
    }

    /// <summary>
    /// Inequalities Left ≠ F^Power(Right) for F(x) = x^q, in primary input order.
    /// Within the declared extension fields these enforce exact periods and disjoint orbits.
    /// </summary>
    public IEnumerable<(string Left, string Right, int Power)> OrbitConditions
    {
        get
        {
            for (var i = 0; i < Primary.Count; i++)
            {
                var p = Primary[i];
                for (var power = 1; power < p.Degree; power++)
                    yield return (p.Orbit, p.Orbit, power);
                for (var j = 0; j < i; j++)
                {
                    var other = Primary[j];
                    if (other.Degree != p.Degree) continue;
                    for (var power = 0; power < p.Degree; power++)
                        yield return (p.Orbit, other.Orbit, power);
                }
            }
        }
    }

    private static LaurentPolynomial GroupOrder(int n)
    {
        var q = LaurentPolynomial.Variable;
        var result = q.Pow(checked((int)((long)n * (n - 1) / 2)));
        for (var i = 1; i <= n; i++) result *= q.Pow(i) - 1;
        return result;
    }

    private LaurentPolynomial ComputeCentralizer()
    {
        var q = LaurentPolynomial.Variable;
        var result = LaurentPolynomial.One;
        foreach (var p in Primary)
        {
            // The sum of squared column lengths is the sum of (2i+1) times row i, starting at i=0.
            // Each run of m equal rows contributes factors (1 - q^(-dk)) for k = 1,...,m.
            long exponent = 0;
            var run = 0;
            for (var i = 0; i < p.Partition.Count; i++)
            {
                var size = p.Partition[i];
                run = i > 0 && size == p.Partition[i - 1] ? run + 1 : 1;
                exponent += (2L * i + 1) * size - run;
                result *= q.Pow(p.Degree * run) - 1;
            }
            result *= q.Pow(checked((int)(p.Degree * exponent)));
        }
        return result;
    }

    private static LaurentPolynomial CountClasses(GLPrimary[] type)
    {
        var result = LaurentPolynomial.One;
        var symmetry = BigInteger.One;
        foreach (var pool in type.GroupBy(p => p.Degree))
        {
            var available = OrbitCount(pool.Key);
            var used = 0;
            GLPrimary? previous = null;
            var run = 0;
            foreach (var p in pool)
            {
                result *= available - used++;
                // Only permutations of identical partitions preserve the assignment.
                run = previous != null && GLPrimary.CompareType(p, previous) == 0 ? run + 1 : 1;
                symmetry *= run;
                previous = p;
            }
        }
        return result * new Rational(1, symmetry);
    }

    // Möbius inversion on the nonzero elements fixed by each power of Frobenius.
    private static LaurentPolynomial OrbitCount(int degree)
    {
        var count = LaurentPolynomial.Zero;
        foreach (var e in Enumerable.Range(1, degree))
            if (degree % e == 0)
                count += Mobius(degree / e) * (LaurentPolynomial.Variable.Pow(e) - 1);
        return count * new Rational(1, degree);
    }

    internal static int Mobius(int n)
    {
        var sign = 1;
        for (var p = 2; p <= n / p; p++)
        {
            if (n % p != 0) continue;
            n /= p;
            if (n % p == 0) return 0;
            sign = -sign;
        }
        return n > 1 ? -sign : sign;
    }
}
