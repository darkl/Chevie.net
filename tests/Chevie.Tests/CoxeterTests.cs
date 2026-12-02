using System.Numerics;
using Chevie;

namespace Chevie.Tests;

public class CoxeterTests
{
    private static readonly IReadOnlyDictionary<string, Func<int, CoxeterGroup>> factories = new Dictionary<string, Func<int, CoxeterGroup>>
    {
        ["A"] = CoxeterGroup.A, ["B"] = CoxeterGroup.B, ["C"] = CoxeterGroup.C,
        ["D"] = CoxeterGroup.D, ["E"] = CoxeterGroup.E,
        ["F"] = _ => CoxeterGroup.F4(), ["G"] = _ => CoxeterGroup.G2()
    };

    [Theory]
    [InlineData("A", 0, 1, 0)] [InlineData("A", 1, 2, 1)]
    [InlineData("A", 2, 6, 3)] [InlineData("A", 3, 24, 6)]
    [InlineData("B", 1, 2, 1)] [InlineData("B", 2, 8, 4)] [InlineData("B", 3, 48, 9)]
    [InlineData("C", 3, 48, 9)] [InlineData("D", 2, 4, 2)] [InlineData("D", 3, 24, 6)]
    [InlineData("D", 4, 192, 12)] [InlineData("E", 6, 51840, 36)]
    [InlineData("E", 7, 2903040, 63)] [InlineData("E", 8, 696729600, 120)]
    [InlineData("F", 4, 1152, 24)] [InlineData("G", 2, 12, 6)]
    public void FiniteCrystallographicFoundationsSatisfyCoxeterRelations(string family, int rank, int order, int positiveRoots)
    {
        var w = factories[family](rank);
        Assert.Equal(new BigInteger(order), w.Order);
        Assert.Equal(positiveRoots, w.PositiveRootCount);
        Assert.Equal(rank, w.Degrees.Count);
        Assert.Equal(2 * positiveRoots, w.Roots.Count);
        Assert.Equal(positiveRoots, w.LongestElement.Length);
        Assert.Equal(w.Identity, w.LongestElement.Pow(2));
        for (var s = 0; s < rank; s++)
        {
            Assert.Equal(w.Identity, w.Generator(s).Pow(2));
            Assert.Equal(1, w.Generator(s).Length);
            for (var t = 0; t < rank; t++)
                Assert.Equal(w.Identity, (w.Generator(s) * w.Generator(t)).Pow(w.Cartan.CoxeterExponent(s, t)));
        }
    }

    [Fact]
    public void CartanConventionsAndRootPermutationsMatchPyCox()
    {
        var b = CoxeterGroup.B(3);
        Assert.Equal(-2, b.Cartan[0, 1]);
        Assert.Equal(-1, b.Cartan[1, 0]);
        Assert.Equal(-1, CoxeterGroup.C(3).Cartan[0, 1]);
        Assert.Equal(-2, CoxeterGroup.C(3).Cartan[1, 0]);
        Assert.Equal(-1, CoxeterGroup.F4().Cartan[1, 2]);
        Assert.Equal(-2, CoxeterGroup.F4().Cartan[2, 1]);
        var a = CoxeterGroup.A(2);
        Assert.Equal(new[] { 5, 0, 4, 2, 3, 1 }, a.FromWord(0, 1).RootPermutation);
        Assert.Equal(new[] { 0, 1, 0, 2, 1, 0 }, CoxeterGroup.A(3).LongestElement.ReducedWord);
        Assert.Equal(new[] { 2, 5, 6, 8, 9, 12 }, CoxeterGroup.E(6).Degrees);
    }

    [Theory]
    [InlineData("A", 3)] [InlineData("B", 3)] [InlineData("G", 2)] [InlineData("D", 4)]
    public void EnumeratedElementsRoundTripAndHaveTheExpectedLengthDistribution(string family, int rank)
    {
        var w = factories[family](rank);
        var elements = w.EnumerateElements().ToArray();
        Assert.Equal((int)w.Order, elements.Length);
        Assert.Equal(elements.Length, elements.Distinct().Count());
        var q = LaurentPolynomial.Variable;
        var distribution = LaurentPolynomial.Zero;
        foreach (var x in elements)
        {
            Assert.Equal(x, w.FromWord(x.ReducedWord.ToArray()));
            Assert.Equal(x.Length, x.ReducedWord.Count);
            Assert.Equal(w.Identity, x * x.Inverse());
            Assert.Equal(w.Identity, x.Pow((int)x.Order));
            Assert.Equal(w.PositiveRootCount - x.Length, (x * w.LongestElement).Length);
            Assert.True(x.IsBruhatLessThanOrEqualTo(w.LongestElement));
            distribution += q.Pow(x.Length);
        }
        Assert.Equal(w.PoincarePolynomial, distribution);
    }

    [Fact]
    public void BruhatOrderDistinguishesIncomparableElementsAndUsesTheSubwordProperty()
    {
        var w = CoxeterGroup.A(3);
        Assert.True(w.FromWord(0, 2).IsBruhatLessThanOrEqualTo(w.FromWord(0, 1, 2)));
        Assert.False(w.FromWord(0, 1).IsBruhatLessThanOrEqualTo(w.FromWord(1, 0)));
        Assert.False(w.Generator(0).IsBruhatLessThanOrEqualTo(w.Generator(1)));
        Assert.True(w.Identity.IsBruhatLessThanOrEqualTo(w.Identity));
    }

    [Fact]
    public void CustomFiniteCartanMatricesAndProductsUseTheSameRootAlgorithms()
    {
        var a2 = CoxeterGroup.A(2);
        var g2 = new CoxeterGroup(new CartanMatrix(new[,] { { 2, -1 }, { -3, 2 } }));
        Assert.Equal(new BigInteger(12), g2.Order);
        var product = CoxeterGroup.Product(a2, g2);
        Assert.Equal(new BigInteger(72), product.Order);
        Assert.Equal(9, product.PositiveRootCount);
        Assert.Equal(4, product.Rank);
        Assert.Equal(product.FromWord(0, 2), product.FromWord(2, 0));
        Assert.Equal(BigInteger.One, CoxeterGroup.Product().Order);
        var large = CoxeterGroup.A(25);
        Assert.True(large.Order > long.MaxValue);
    }


    [Theory]
    [InlineData("A", 3)] [InlineData("B", 3)] [InlineData("G", 2)]
    public void BruhatOrderAgreesWithEverySubwordInSmallGroups(string family, int rank)
    {
        var w = factories[family](rank);
        var elements = w.EnumerateElements().ToArray();
        foreach (var upper in elements)
        {
            var subwords = new HashSet<CoxeterElement> { w.Identity };
            foreach (var s in upper.ReducedWord)
                subwords.UnionWith(subwords.Select(x => x * w.Generator(s)).ToArray());
            foreach (var lower in elements)
                Assert.Equal(subwords.Contains(lower), lower.IsBruhatLessThanOrEqualTo(upper));
        }
    }

    [Fact]
    public void ReorderedCartanMatricesAndRootsPreserveTheirCoordinates()
    {
        var original = CoxeterGroup.B(3);
        int[] order = [2, 0, 1];
        var entries = new int[3, 3];
        for (var i = 0; i < 3; i++)
            for (var j = 0; j < 3; j++) entries[i, j] = original.Cartan[order[i], order[j]];
        var reordered = new CoxeterGroup(new CartanMatrix(entries));
        Assert.Equal(original.Order, reordered.Order);
        Assert.Equal(original.Degrees, reordered.Degrees);
        var reorderedRoots = reordered.Roots.ToHashSet();
        foreach (var root in original.Roots)
            Assert.Contains(new Root(order.Select(i => root[i]).ToArray()), reorderedRoots);
        BigInteger[] coordinates = [1, 0, 0];
        var simpleRoot = new Root(coordinates);
        coordinates[0] = 7;
        var copy = simpleRoot.ToArray();
        copy[0] = 8;
        Assert.Equal(BigInteger.One, simpleRoot[0]);
        Assert.Equal(simpleRoot, original.Cartan.Reflect(original.Cartan.Reflect(simpleRoot, 1), 1));
    }

    [Fact]
    public void HandlesNegativePowersAndRejectsNullProductFactors()
    {
        var w = CoxeterGroup.G2();
        var coxeterElement = w.FromWord(0, 1);
        Assert.Equal(coxeterElement.Inverse(), coxeterElement.Pow(-1));
        Assert.Equal(w.Identity, w.Generator(0).Pow(int.MinValue));
        Assert.Throws<ArgumentException>(() => CoxeterGroup.Product(w, null!));
    }

    [Fact]
    public void ValidatesFiniteCartanMatricesAndBoundsEnumeration()
    {
        Assert.Throws<ArgumentException>(() => new CartanMatrix(new[,] { { 2, -2 }, { -2, 2 } }));
        Assert.Throws<ArgumentException>(() => new CartanMatrix(new[,] { { 1, -1 }, { -1, 2 } }));
        Assert.Throws<ArgumentException>(() => new CartanMatrix(new[,] { { 2, 0 }, { -1, 2 } }));
        Assert.Throws<ArgumentException>(() => new CartanMatrix(new[,] { { 2, -1, -1 }, { -1, 2, -1 }, { -1, -1, 2 } }));
        Assert.Throws<ArgumentException>(() => new CartanMatrix(new int[2, 3]));
        Assert.Throws<ArgumentOutOfRangeException>(() => CoxeterGroup.E(5));
        Assert.Throws<ArgumentOutOfRangeException>(() => CoxeterGroup.B(0));
        var w = CoxeterGroup.A(3);
        Assert.Throws<ArgumentOutOfRangeException>(() => w.FromWord(3));
        Assert.Throws<ArgumentException>(() => w.Identity * CoxeterGroup.A(3).Identity);
        Assert.Throws<InvalidOperationException>(() => CoxeterGroup.E(8).EnumerateElements(100).ToArray());
        var matrix = new[,] { { 2, -1 }, { -1, 2 } };
        var cartan = new CartanMatrix(matrix);
        matrix[0, 0] = 0;
        var copy = cartan.ToArray();
        copy[0, 0] = 0;
        Assert.Equal(2, cartan[0, 0]);
    }
}
