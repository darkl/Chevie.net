using System.Numerics;

namespace Chevie.Tests;

public class SpinOrbitIndependentTests
{
    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(7)]
    [InlineData(9)]
    [InlineData(25)]
    [InlineData(27)]
    public void SmallCyclicGridsRecoverThePrimitivePoolsAndTheirMarkedSides(int q)
    {
        foreach (var vector in new[] { false, true })
        foreach (var cover in vector ? new[] { 1 } : new[] { 1, -1 })
        foreach (var d in new[] { 1, 2 })
        foreach (var exchanged in new[] { false, true })
        {
            var rank = exchanged ? 2 * d : d;
            var catalog = vector ? SpinOrbitCatalog.Vector(rank, q % 8) : SpinOrbitCatalog.Dual(rank, q % 8, cover);
            var single = catalog.Families.Where(f => f.OppositeSize == 0 && f.Coordinates.Count == 1 &&
                f.Coordinates[0].Pool.Degree == d && f.Coordinates[0].Pool.Exchanged == exchanged &&
                f.Coordinates[0].First.Count != 0).ToArray();
            foreach (var sign in new[] { 1, -1 })
            {
                var starts = Grid(q, d, sign, exchanged, vector, cover);
                var groups = single.Where(f => f.Coordinates[0].Pool.Sign == sign).ToArray();
                Assert.NotEmpty(groups);
                Assert.Equal(starts.Count, groups.Sum(f => (int)f.Count(q)));
                foreach (var f in groups)
                {
                    var mark = f.Coordinates[0].Pool.QuadraticSign;
                    var expected = starts.Where(s => s.Value == mark).Select(s => s.Key).Order();
                    Assert.Equal(expected, f.Representatives(q).Select(t => t.Phases.Single()));
                }
            }
        }
    }

    // Work in integer units of a common cyclic grid. Follow all four images
    // until the first return, independently of the catalog's start formula,
    // Möbius inversion and quadratic bias polynomials.
    private static Dictionary<Rational, int?> Grid(int q, int d, int sign, bool exchange, bool vector, int cover)
    {
        var power = (int)BigInteger.Pow(q, d);
        var period = power - sign;
        var size = (q - 1) * period;
        var mu = cover == 1 ? 0 : period;
        var starts = new Dictionary<Rational, int?>();
        for (var x = 0; x < size; ++x)
        {
            var inverse = (mu - x + size) % size;
            var images = new[] { x, (x + size / 2) % size, inverse, (inverse + size / 2) % size };
            if (images.Distinct().Count() != 4) continue;
            var orbit = new HashSet<int>();
            var y = x;
            for (var i = 0; i < d; ++i)
            {
                orbit.UnionWith([y, (y + size / 2) % size, (mu - y + size) % size, (mu - y + 3 * size / 2) % size]);
                y = y * q % size;
                if (images.Contains(y)) break;
            }
            if (orbit.Count != 4 * d || y != images[(sign == 1 ? 0 : 2) + (exchange ? 1 : 0)]) continue;
            int Character(int z) => (long)z * (exchange ? power * power - 1 : period) % (2 * size) == 0 ? 1 : -1;
            var representatives = vector && !exchange && orbit.Any(z => Character(z) == 1)
                ? orbit.Where(z => Character(z) == 1) : orbit;
            var start = representatives.Min();
            starts[new Rational(start, size)] = vector ? Character(start) : null;
        }
        return starts;
    }

    [Fact]
    public void RepeatedPoolsChooseIncreasingResiduesRegardlessOfDecoration()
    {
        var catalog = SpinOrbitCatalog.Dual(2, 1);
        var family = catalog.Families.Single(f => f.Label == "GL1[1|] GL1[|1]");
        // The split four-sets over F17 start at 1, 2 and 3 sixteenths.
        Assert.Equal(3, family.Count(17));
        Assert.Equal(["1,2", "1,3", "2,3"], family.Representatives(17).Select(t => string.Join(',', t.Residues)));
        Assert.Throws<ArgumentException>(() => family.Representative(17, [2, 1]));
        Assert.Throws<ArgumentException>(() => family.Representative(17, [1, 1]));
        Assert.Empty(family.Representatives(9));
        var digits = new BigInteger[] { 1, 3 };
        var point = family.Representative(17, digits);
        digits[0] = 2;
        Assert.Equal(1, point.Residues[0]);
        Assert.Throws<NotSupportedException>(() => ((IList<Rational>)point.Phases)[0] = 0);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)family.Coordinates[0].First)[0] = 2);
    }

    [Fact]
    public void SquareSideCanDifferFromTheLeastUnmarkedStart()
    {
        var vector = SpinOrbitCatalog.Vector(1, 7).Families.First(f => f.Label == "GL1[1|]");
        var dual = SpinOrbitCatalog.Dual(1, 7).Families.First(f => f.Label == "GL1[1|]");
        Assert.Equal(new Rational(1, 3), vector.Representatives(7).Single().Phases.Single());
        Assert.Equal(new Rational(1, 6), dual.Representatives(7).Single().Phases.Single());
        Assert.Throws<ArgumentException>(() => vector.Representative(7, [1]));
        var twisted = SpinOrbitCatalog.Dual(1, 1, -1).Families.Single(f => f.Label == "U1[1|]");
        var marked = twisted.Representative(9, [0]);
        Assert.Equal(new Rational(1, 8), marked.Multiplier);
        Assert.Equal(new Rational(1, 80), marked.Phases.Single());
    }

    [Fact]
    public void CountsAndDirectStartsRemainExactAtLargeExtensionDegrees()
    {
        var field = BigInteger.Pow(3, 100);
        var family = SpinOrbitCatalog.Dual(1, 1).Families.Single(f => f.Label == "GL1[1|]");
        Assert.Equal((field - 5) / 4, family.Count(field));
        var k = (field - 5) / 4;
        Assert.Equal(new Rational(k, field - 1), family.Representative(field, [k]).Phases.Single());
        var prime = (BigInteger.One << 61) - 1;
        var empty = SpinOrbitCatalog.Vector(0, 7).Families.Single();
        Assert.Equal(1, empty.Count(prime));
        Assert.Throws<ArgumentOutOfRangeException>(() => empty.Representative(prime, []));
        Assert.Empty(empty.Representatives(7).Single().Residues);
    }

    [Fact]
    public void PagesAndReplayAreScopedToTheExactOrbitBranch()
    {
        var catalog = SpinOrbitCatalog.Dual(1, 3);
        var first = catalog.Page(limit: 2);
        Assert.NotNull(first.NextOffset);
        Assert.Equal(2, first.NextOffset.Value);
        var tail = catalog.Page(first.NextOffset.Value, 3);
        Assert.Null(tail.NextOffset);
        Assert.Equal(["", "GL1[1|]", "GL1[|1]", "U1[1|]", "U1[|1]"],
            first.Items.Concat(tail.Items).Select(f => f.Label));
        var id = first.Items[1].Id;
        Assert.Equal("spin-orbits/v1/1/3/dual/1/1/i0:GL1%5B1%7C%5D", id);
        foreach (var other in new[] { SpinOrbitCatalog.Dual(1, 3, -1), SpinOrbitCatalog.Vector(1, 3),
            SpinOrbitCatalog.Dual(1, 7), SpinOrbitCatalog.Dual(2, 3) })
            Assert.Throws<ArgumentException>(() => other.Family(id));
        Assert.Throws<ArgumentException>(() => catalog.Family(id + "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Page(limit: 0));
        var f = catalog.Family(id);
        Assert.Throws<ArgumentException>(() => f.Representative(3, []));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.Representative(7, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.Count(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.Count(35));
        Assert.Throws<ArgumentOutOfRangeException>(() => SpinOrbitCatalog.Vector(-1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => SpinOrbitCatalog.Dual(1, 9));
        Assert.Throws<ArgumentOutOfRangeException>(() => SpinOrbitCatalog.Dual(1, 1, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Available(1, 0, false));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Available(0, 1, false));
        Assert.Throws<ArgumentException>(() => catalog.Available(1, 1, false, 1));
        var vector = SpinOrbitCatalog.Vector(1, 3);
        Assert.Throws<ArgumentOutOfRangeException>(() => vector.Available(1, 1, false));
        Assert.Throws<ArgumentException>(() => vector.Available(1, 1, false, -1));
        Assert.Throws<ArgumentException>(() => vector.Available(1, 1, true, -1));
    }
}
