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

    internal IReadOnlyList<TypeAPrimary> Primary => primary;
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
        classSize = new(() => GroupOrder(dimension).DivideExact(CentralizerOrder));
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

    // The e-th iterate fixes q^e − s^e nonzero elements, with s = −1 in GU and +1 in GL.
    internal LaurentPolynomial FixedPoints(int e) =>
        LaurentPolynomial.Variable.Pow(e) - (unitary && e % 2 != 0 ? -1 : 1);

    private LaurentPolynomial GroupOrder(int n)
    {
        var q = LaurentPolynomial.Variable;
        var result = q.Pow(checked((int)((long)n * (n - 1) / 2)));
        for (var i = 1; i <= n; i++) result *= FixedPoints(i);
        return result;
    }

    private LaurentPolynomial ComputeCentralizer()
    {
        var q = LaurentPolynomial.Variable;
        var result = LaurentPolynomial.One;
        foreach (var p in primary)
        {
            // The sum of squared column lengths is the sum of (2i+1) times row i, starting at i=0.
            // A run of m equal rows gives factors q^(dk) − s^(dk), k = 1,...,m.
            // The return on a GU multiplicity space is unitary precisely for odd degree d.
            long exponent = 0;
            var run = 0;
            for (var i = 0; i < p.Partition.Count; i++)
            {
                var size = p.Partition[i];
                run = i > 0 && size == p.Partition[i - 1] ? run + 1 : 1;
                exponent += (2L * i + 1) * size - run;
                result *= FixedPoints(p.Degree * run);
            }
            result *= q.Pow(checked((int)(p.Degree * exponent)));
        }
        return result;
    }

    private LaurentPolynomial CountClasses(TypeAPrimary[] type)
    {
        var result = LaurentPolynomial.One;
        var symmetry = BigInteger.One;
        foreach (var pool in type.GroupBy(p => p.Degree))
        {
            var available = OrbitCount(pool.Key);
            var used = 0;
            TypeAPrimary? previous = null;
            var run = 0;
            foreach (var p in pool)
            {
                result *= available - used++;
                // Only permutations of identical partitions preserve the assignment.
                run = previous != null && TypeAPrimary.CompareType(p, previous) == 0 ? run + 1 : 1;
                symmetry *= run;
                previous = p;
            }
        }
        return result * new Rational(1, symmetry);
    }

    // Möbius inversion on the nonzero elements fixed by each power of Frobenius.
    private LaurentPolynomial OrbitCount(int degree)
    {
        var count = LaurentPolynomial.Zero;
        foreach (var e in Enumerable.Range(1, degree))
            if (degree % e == 0)
                count += Mobius(degree / e) * FixedPoints(e);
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
