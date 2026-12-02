using System.Numerics;

namespace Chevie;

/// <summary>A finite crystallographic Coxeter group acting on its integral root system.</summary>
public sealed class CoxeterGroup
{
    private readonly CoxeterElement[] generators;
    private readonly Lazy<CoxeterElement> longestElement;
    private readonly Lazy<LaurentPolynomial> poincarePolynomial;
    public string Name { get; }
    public CartanMatrix Cartan { get; }
    public int Rank => Cartan.Rank;
    public IReadOnlyList<Root> Roots { get; }
    public int PositiveRootCount => Roots.Count / 2;
    /// <summary>Reflection degrees, computed from the positive-root height distribution.</summary>
    public IReadOnlyList<int> Degrees { get; }
    /// <summary>The exact group order, without enumerating its elements.</summary>
    public BigInteger Order { get; }
    public CoxeterElement Identity { get; }
    public CoxeterElement LongestElement => longestElement.Value;
    public LaurentPolynomial PoincarePolynomial => poincarePolynomial.Value;

    public CoxeterGroup(CoxeterFamily family) : this((family ?? throw new ArgumentNullException(nameof(family))).Cartan)
        => Name = family.Name;

    public CoxeterGroup(CartanMatrix cartan)
    {
        ArgumentNullException.ThrowIfNull(cartan);
        Cartan = cartan;
        Name = "Custom" + Rank;
        Roots = Array.AsReadOnly(GenerateRoots());
        var counts = Roots.Take(PositiveRootCount).GroupBy(r => checked((int)r.Height)).ToDictionary(g => g.Key, g => g.Count());
        var degrees = new List<int>();
        var maximum = counts.Keys.DefaultIfEmpty(0).Max();
        for (var height = 1; height <= maximum; height++)
        {
            var multiplicity = counts.GetValueOrDefault(height) - counts.GetValueOrDefault(height + 1);
            for (var k = 0; k < multiplicity; k++) degrees.Add(height + 1);
        }
        Degrees = degrees.AsReadOnly();
        Order = degrees.Aggregate(BigInteger.One, (product, d) => product * d);
        var indices = Roots.Select((r, i) => (r, i)).ToDictionary(pair => pair.r, pair => pair.i);
        Identity = new(this, Enumerable.Range(0, Roots.Count).ToArray());
        generators = Enumerable.Range(0, Rank).Select(s => new CoxeterElement(this,
            Roots.Select(r => indices[Cartan.Reflect(r, s)]).ToArray())).ToArray();
        longestElement = new(() =>
        {
            var element = Identity;
            while (element.Length < PositiveRootCount)
            {
                var next = generators.Select(s => element * s).First(x => x.Length > element.Length);
                element = next;
            }
            return element;
        });
        poincarePolynomial = new(() => degrees.Aggregate(LaurentPolynomial.One,
            (product, degree) => product * new LaurentPolynomial(Enumerable.Repeat(Rational.One, degree))));
    }

    private Root[] GenerateRoots()
    {
        var seen = new HashSet<Root>();
        var queue = new Queue<Root>();
        for (var i = 0; i < Rank; i++)
        {
            var coefficients = new BigInteger[Rank];
            coefficients[i] = 1;
            var root = new Root(coefficients);
            seen.Add(root);
            queue.Enqueue(root);
        }
        while (queue.TryDequeue(out var root))
            for (var s = 0; s < Rank; s++)
            {
                var image = Cartan.Reflect(root, s);
                if (seen.Add(image)) queue.Enqueue(image);
            }
        var positive = seen.Where(r => r.IsPositive).ToList();
        positive.Sort((a, b) =>
        {
            var byHeight = a.Height.CompareTo(b.Height);
            if (byHeight != 0) return byHeight;
            for (var i = 0; i < Rank; i++)
            {
                var byCoefficient = b[i].CompareTo(a[i]);
                if (byCoefficient != 0) return byCoefficient;
            }
            return 0;
        });
        return [.. positive, .. positive.Select(r => -r)];
    }

    public CoxeterElement Generator(int index)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(index);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(index, Rank);
        return generators[index];
    }

    /// <summary>Generators are zero based. Words act on roots from left to right, as in PyCox.</summary>
    public CoxeterElement FromWord(params int[] word)
    {
        ArgumentNullException.ThrowIfNull(word);
        var element = Identity;
        foreach (var s in word) element *= Generator(s);
        return element;
    }

    /// <summary>Enumerates small groups only; raises before enumeration if Order exceeds maxElements.</summary>
    public IEnumerable<CoxeterElement> EnumerateElements(int maxElements = 100000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maxElements, 1);
        if (Order > maxElements) throw new InvalidOperationException("Group order exceeds the explicit enumeration limit.");
        var seen = new HashSet<CoxeterElement> { Identity };
        var queue = new Queue<CoxeterElement>();
        queue.Enqueue(Identity);
        while (queue.TryDequeue(out var element))
        {
            yield return element;
            foreach (var s in generators)
            {
                var next = element * s;
                if (seen.Add(next)) queue.Enqueue(next);
            }
        }
    }

    /// <summary>Forms the direct product, with generators in factor order; no factors gives the trivial group.</summary>
    public static CoxeterGroup Product(params CoxeterGroup[] factors)
    {
        ArgumentNullException.ThrowIfNull(factors);
        if (factors.Any(f => f is null)) throw new ArgumentException("Product factors must not contain null.", nameof(factors));
        var rank = factors.Sum(f => f.Rank);
        var matrix = new int[rank, rank];
        var offset = 0;
        foreach (var factor in factors)
        {
            for (var i = 0; i < factor.Rank; i++)
                for (var j = 0; j < factor.Rank; j++) matrix[offset + i, offset + j] = factor.Cartan[i, j];
            offset += factor.Rank;
        }
        return new(new CartanMatrix(matrix));
    }
    public static CoxeterGroup A(int rank) => new(CoxeterFamily.A(rank));
    public static CoxeterGroup B(int rank) => new(CoxeterFamily.B(rank));
    public static CoxeterGroup C(int rank) => new(CoxeterFamily.C(rank));
    public static CoxeterGroup D(int rank) => new(CoxeterFamily.D(rank));
    public static CoxeterGroup E(int rank) => new(CoxeterFamily.E(rank));
    public static CoxeterGroup F4() => new(CoxeterFamily.F4());
    public static CoxeterGroup G2() => new(CoxeterFamily.G2());
}
