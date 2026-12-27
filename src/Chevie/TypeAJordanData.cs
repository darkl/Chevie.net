using System.Numerics;

namespace Chevie;

// Adapted from TsChevie's GeneralLinearClasses.ts and UnitaryClassCatalog.ts (MIT, see PROVENANCE.md).
internal sealed class TypeAJordanData
{
    private readonly TypeAPrimary[] primary;
    private readonly bool unitary;
    private readonly Lazy<LaurentPolynomial> centralizerOrder;
    private readonly Lazy<LaurentPolynomial> classSize;
    private readonly Lazy<LaurentPolynomial> classMultiplicity;
    private readonly Lazy<IReadOnlyList<OrbitCapacity>> capacities;

    internal IReadOnlyList<TypeAPrimary> Primary => primary;
    internal IReadOnlyList<OrbitCapacity> Capacities => capacities.Value;
    internal bool Unitary => unitary;
    internal string TypeName { get; }
    internal LaurentPolynomial CentralizerOrder => centralizerOrder.Value;
    internal LaurentPolynomial ClassSize => classSize.Value;
    internal LaurentPolynomial ClassMultiplicity => classMultiplicity.Value;

    internal static (IReadOnlyList<T> Primary, TypeAJordanData Data) Create<T>(
        int dimension, T[] primary, Func<T, TypeAPrimary> describe, bool unitary) where T : class
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 1);
        ArgumentNullException.ThrowIfNull(primary);
        var copy = GLOrbitLabels.Snapshot(primary, dimension, entry =>
        {
            var p = describe(entry);
            return (p.Orbit, p.Degree, p.Multiplicity);
        }, nameof(primary), "Each orbit must have a distinct name.",
            "The primary components must account for the full dimension.");
        return (copy, new TypeAJordanData(dimension, copy.Select(describe).ToArray(), unitary));
    }

    private TypeAJordanData(int dimension, TypeAPrimary[] primary, bool unitary)
    {
        this.primary = primary;
        this.unitary = unitary;
        var type = primary.Order(Comparer<TypeAPrimary>.Create(TypeAPrimary.CompareType)).ToArray();
        TypeName = string.Join(" | ", type.Select(p => p.TypeLabel));
        centralizerOrder = new(ComputeCentralizer);
        classSize = new(() => GroupOrder(dimension, unitary).DivideExact(CentralizerOrder));
        // Rows, columns and the multiplicity polynomial use the same exact-period supplies.
        capacities = new(() => Array.AsReadOnly(type.GroupBy(p => p.Degree)
            .Select(g => new OrbitCapacity(g.Key, g.Count(), OrbitSupply(g.Key, 0, 1, unitary))).ToArray()));
        classMultiplicity = new(() => CountClasses(type));
    }

    internal IEnumerable<(string Left, string Right, int Power)> OrbitConditions
    {
        get
        {
            for (var i = 0; i < primary.Length; i++)
            {
                var p = primary[i];
                for (var power = 1; power < p.Degree; power++)
                    yield return (p.Orbit, p.Orbit, power);
                for (var j = 0; j < i; j++)
                {
                    var other = primary[j];
                    if (other.Degree != p.Degree) continue;
                    for (var power = 0; power < p.Degree; power++)
                        yield return (p.Orbit, other.Orbit, power);
                }
            }
        }
    }

    // On a GU orbit the d-th return is unitary exactly for odd d.
    internal bool UnitaryReturn(int degree) => unitary && degree % 2 != 0;

    // The e-th iterate fixes q^e − s^e nonzero elements, with s = −1 in GU and +1 in GL.
    internal static LaurentPolynomial FixedPoints(int e, bool unitary) =>
        LaurentPolynomial.Variable.Pow(e) - (unitary && e % 2 != 0 ? -1 : 1);

    internal static LaurentPolynomial GroupOrder(int n, bool unitary)
    {
        var q = LaurentPolynomial.Variable;
        var result = q.Pow(checked((int)((long)n * (n - 1) / 2)));
        for (var i = 1; i <= n; i++) result *= FixedPoints(i, unitary);
        return result;
    }

    private LaurentPolynomial ComputeCentralizer()
    {
        var result = LaurentPolynomial.One;
        foreach (var p in primary)
            result *= PrimaryCentralizer(p.Partition, p.Degree, UnitaryReturn(p.Degree));
        return result;
    }

    // A GU orbit has unitary return only in odd degree. For Sp the trace sign
    // determines the return independently of the degree.
    internal static LaurentPolynomial PrimaryCentralizer(IReadOnlyList<int> partition, int degree, bool unitaryReturn)
    {
        var q = LaurentPolynomial.Variable;
        var result = LaurentPolynomial.One;
        // Sum of squared column lengths = sum of (2i+1) times row i, starting at i=0.
        // A run of m equal rows gives factors q^(dk) − s^k, k = 1,...,m.
        long exponent = 0;
        var run = 0;
        for (var i = 0; i < partition.Count; i++)
        {
            var size = partition[i];
            run = i > 0 && size == partition[i - 1] ? run + 1 : 1;
            exponent += (2L * i + 1) * size - run;
            result *= q.Pow(checked(degree * run)) - (unitaryReturn && run % 2 != 0 ? -1 : 1);
        }
        return result * q.Pow(checked((int)(degree * exponent)));
    }

    private LaurentPolynomial CountClasses(TypeAPrimary[] type)
    {
        var result = LaurentPolynomial.One;
        var start = 0;
        foreach (var capacity in Capacities)
        {
            var pool = new ArraySegment<TypeAPrimary>(type, start, capacity.Required);
            result *= CountAssignments(pool, capacity.Available, (a, b) => TypeAPrimary.CompareType(a, b) == 0);
            start += capacity.Required;
        }
        return result;
    }

    // Within one orbit pool only permutations of identical partitions preserve the assignment.
    internal static LaurentPolynomial CountAssignments<T>(IEnumerable<T> sorted, LaurentPolynomial available,
        Func<T, T, bool> equal) where T : class
    {
        var result = LaurentPolynomial.One;
        var symmetry = BigInteger.One;
        var used = 0;
        T? previous = null;
        var run = 0;
        foreach (var p in sorted)
        {
            result *= available - used++;
            run = previous != null && equal(p, previous) ? run + 1 : 1;
            symmetry *= run;
            previous = p;
        }
        return result * new Rational(1, symmetry);
    }

    // Exact-period orbits with determinant in a specified residue class.
    // Restricting a degree d orbit to period e multiplies its determinant
    // exponent by d/e. Modulus one recovers the full GL or GU supply.
    internal static LaurentPolynomial OrbitSupply(int degree, int residue, int modulus, bool unitary)
    {
        var count = LaurentPolynomial.Zero;
        foreach (var e in Divisors(degree))
        {
            var divisor = (int)BigInteger.GreatestCommonDivisor(degree / e, modulus);
            if (residue % divisor == 0)
                count += Mobius(degree / e) * divisor * FixedPoints(e, unitary);
        }
        return count * new Rational(1, (long)degree * modulus);
    }

    internal static IEnumerable<int> Divisors(int n) =>
        Enumerable.Range(1, n).Where(d => n % d == 0);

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
