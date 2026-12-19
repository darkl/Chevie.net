using System.Text.Json;

namespace Chevie;

// Adapted from TsChevie's SymplecticClassCatalog and TraceOrbitCounts (MIT, see PROVENANCE.md).
/// <summary>A symbolic rational Jordan class profile for Sp(2n, q) in odd characteristic.</summary>
/// <remarks>
/// The multiplier is one. To realize the profile, choose distinct trace orbits of
/// the indicated exact degrees and signs, excluding traces ±2. Check
/// <see cref="ClassMultiplicity"/> for availability at the desired odd prime power.
/// The two self-dual eigenspaces carry independent rational labels.
/// </remarks>
public sealed class SpJordanClass
{
    private readonly Lazy<LaurentPolynomial> centralizerOrder;
    private readonly Lazy<LaurentPolynomial> classSize;
    private readonly Lazy<LaurentPolynomial> classMultiplicity;

    /// <summary>The positive even dimension of the symplectic space.</summary>
    public int Dimension { get; }

    /// <summary>
    /// Formal eigenvalues x1, x2, … with their blocks, ordered by trace degree,
    /// split before nonsplit, then by multiplicity and lexicographic partition.
    /// </summary>
    public IReadOnlyList<(string Orbit, SpPrimary Block)> Primary { get; }

    /// <summary>Present self-dual spaces, with +1 before −1.</summary>
    public IReadOnlyList<SpSelfDualBlock> SelfDual { get; }

    /// <summary>Canonical TsChevie profile name, including the square multiplier branch and rational labels.</summary>
    public string TypeName { get; }

    /// <summary>True when every Jordan block has size one.</summary>
    public bool IsSemisimple => Primary.All(p => p.Block.Partition[0] == 1) && SelfDual.All(b => b.Partition[0] == 1);

    /// <summary>Required and available numbers of distinct trace orbits for each degree and sign in use.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities { get; }

    /// <summary>The number of rational classes of this profile, accounting for repeated equal partitions.</summary>
    public LaurentPolynomial ClassMultiplicity => classMultiplicity.Value;

    /// <summary>The centralizer order of one representative, including all rational component factors.</summary>
    public LaurentPolynomial CentralizerOrder => centralizerOrder.Value;

    /// <summary>The number of elements in one rational class as a polynomial in q.</summary>
    public LaurentPolynomial ClassSize => classSize.Value;

    /// <summary>Copies and normalizes the factors and checks their combined rank.</summary>
    /// <param name="dimension">The defining dimension 2n.</param>
    /// <param name="primary">One factor per distinct trace orbit away from the self-dual eigenvalues.</param>
    /// <param name="selfDual">At most one rational unipotent label per self-dual eigenvalue.</param>
    /// <exception cref="ArgumentNullException">An array or an entry is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The dimension is nonpositive or odd.</exception>
    /// <exception cref="ArgumentException">A root repeats or the factors do not fill the dimension.</exception>
    public SpJordanClass(int dimension, SpPrimary[] primary, params SpSelfDualBlock[] selfDual)
    {
        if (dimension < 2 || dimension % 2 != 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        ArgumentNullException.ThrowIfNull(primary);
        ArgumentNullException.ThrowIfNull(selfDual);
        long rank = 0;
        foreach (var p in primary)
        {
            ArgumentNullException.ThrowIfNull(p, nameof(primary));
            rank = checked(rank + (long)p.Degree * p.Multiplicity);
        }
        foreach (var b in selfDual)
        {
            ArgumentNullException.ThrowIfNull(b, nameof(selfDual));
            rank = checked(rank + b.Rank);
        }
        if (selfDual.DistinctBy(b => b.Root).Count() != selfDual.Length)
            throw new ArgumentException("Each self-dual eigenvalue can occur only once.", nameof(selfDual));
        if (rank != dimension / 2)
            throw new ArgumentException("The primary factors must account for the full symplectic dimension.");

        Dimension = dimension;
        var sorted = primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
        Primary = Array.AsReadOnly(sorted.Select((p, i) => (FormattableString.Invariant($"x{i + 1}"), p)).ToArray());
        SelfDual = Array.AsReadOnly(selfDual.OrderByDescending(b => b.Root).ToArray());
        TypeName = "square|" + JsonSerializer.Serialize(new
        {
            primary = sorted.Select(p => new { degree = p.Degree, sign = p.Sign, partition = p.Partition }),
            selfDual = SelfDual.Select(b => new
            {
                root = b.Root == 1 ? "plus" : "minus", rank = b.Rank, unipotentLabel = b.UnipotentLabel
            })
        });

        var pools = sorted.GroupBy(p => (p.Degree, p.Sign)).ToArray();
        OrbitCapacities = Array.AsReadOnly(pools.Select(g =>
            (g.Key.Degree, g.Key.Sign, g.Count(), TraceOrbitCount(g.Key.Degree, g.Key.Sign))).ToArray());
        classMultiplicity = new(() =>
        {
            var count = LaurentPolynomial.One;
            for (var i = 0; i < pools.Length; i++)
                count *= TypeAJordanData.CountAssignments(pools[i], OrbitCapacities[i].Available,
                    (a, b) => SpPrimary.Compare(a, b) == 0);
            return count;
        });
        centralizerOrder = new(() =>
        {
            var order = LaurentPolynomial.One;
            foreach (var p in sorted)
                order *= TypeAJordanData.PrimaryCentralizer(p.Partition, p.Degree, unitaryReturn: p.Sign == -1);
            foreach (var b in SelfDual) order *= b.Centralizer;
            return order;
        });
        classSize = new(() => GroupOrder(dimension / 2).DivideExact(CentralizerOrder));
    }

    // For traces in a proper subfield of even index, every nonzero
    // discriminant becomes a square. Exclude the two traces ±2 throughout.
    private static LaurentPolynomial TraceOrbitCount(int degree, int sign)
    {
        var sum = LaurentPolynomial.Zero;
        for (var e = 1; e <= degree; e++)
        {
            if (degree % e != 0) continue;
            var index = degree / e;
            var coefficient = TypeAJordanData.Mobius(index);
            if (coefficient == 0 || index % 2 == 0 && sign == -1) continue;
            var traces = LaurentPolynomial.Variable.Pow(e) - 2;
            sum += coefficient * (index % 2 == 0 ? 2 * traces : traces - sign);
        }
        return sum * new Rational(1, 2L * degree);
    }

    internal static LaurentPolynomial GroupOrder(int rank)
    {
        var weyl = CoxeterGroup.C(rank);
        var q = LaurentPolynomial.Variable;
        return weyl.Degrees.Aggregate(q.Pow(weyl.PositiveRootCount), (order, d) => order * (q.Pow(d) - 1));
    }
}
