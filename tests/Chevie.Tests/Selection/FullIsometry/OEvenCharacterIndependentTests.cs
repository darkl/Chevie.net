using System.Numerics;

namespace Chevie.Tests;

public class OEvenCharacterIndependentTests
{
    [Theory]
    [InlineData(1, 1152, 25)]
    [InlineData(-1, 1440, 22)]
    public void FourSpaceClassAlgebraRecoversTheDegreeMultisetsByCliffordType(int witt, int order, int count)
    {
        var (signs, sizes, inverse, products) = FourSpaceIsometries.ClassAlgebra(witt);
        var catalog = OrdinaryCharacterSelector.OEven(2, witt, qMod4: 3);
        Assert.Equal(order, sizes.Sum());
        Assert.Equal(count, signs.Length);
        Assert.Equal(new BigInteger(count), catalog.CharacterCount(3));
        var rows = catalog.Characters(limit: 64).Items;
        BigInteger[] Degrees(OEvenExtension type) => rows.Where(r => r.Extension == type)
            .SelectMany(r => Enumerable.Repeat(r.Degree.Evaluate(3).Numerator, (int)catalog.Multiplicity(r.Id, 3)))
            .Order().ToArray();
        var extensions = Degrees(OEvenExtension.Positive);
        Assert.Equal(extensions, Degrees(OEvenExtension.Negative));
        var induced = Degrees(OEvenExtension.Induced);

        // The class sum K acts by |K| chi(K)/d. By row orthogonality
        // sum_K (|G|/|K|) K K^{-1} acts by (|G|/d)^2 on a degree d row.
        // Tensoring by det swaps the two extensions and fixes induced
        // characters. The det-negative subspace therefore counts one
        // of each extension pair. The positive one also counts inductions.
        foreach (var sign in new[] { -1, 1 })
        {
            var indices = Enumerable.Range(0, count).Where(i => signs[i] == sign).ToArray();
            var n = indices.Length;
            var degrees = sign < 0 ? extensions : extensions.Concat(induced).ToArray();
            Assert.Equal(n, degrees.Length);
            Assert.All(degrees, d => Assert.Equal(BigInteger.Zero, order % d));
            var op = new BigInteger[n, n];
            for (var a = 0; a < n; a++)
            for (var b = 0; b < n; b++)
            for (var k = 0; k < count; k++)
            for (var t = 0; t < count; t++)
                op[a, b] += order / sizes[k] * products[k, indices[a], t] * products[inverse[k], t, indices[b]];

            // Newton's identities determine the full multiset from these n traces.
            var power = op;
            for (var r = 1; r <= n; r++)
            {
                var trace = BigInteger.Zero;
                for (var i = 0; i < n; i++) trace += power[i, i];
                Assert.Equal(degrees.Aggregate(BigInteger.Zero, (s, d) => s + BigInteger.Pow(order / d, 2 * r)), trace);
                if (r == n) break;
                var next = new BigInteger[n, n];
                for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                for (var k = 0; k < n; k++) next[i, j] += power[i, k] * op[k, j];
                power = next;
            }
        }
    }

    [Theory]
    [InlineData(1, 9)]
    [InlineData(-1, 9)]
    [InlineData(1, 27)]
    [InlineData(-1, 27)]
    public void GraphFixesEachConstituentAndTheSpinorTwistSeparately(int witt, int q)
    {
        var catalog = OrdinaryCharacterSelector.OEven(2, witt, q % 4);
        var rows = catalog.Characters(limit: 64).Items;
        static bool TwoPlanes(SOEvenCharacterFamily r) => r.Positive is { Rank: 1, WittSign: 1 } && r.Negative?.Rank == 1;
        var four = rows.Where(r => TwoPlanes(r.Orthogonal)).ToArray();
        Assert.Equal(new int?[] { 0, 0, 1, 1 }, four.Select(r => r.Orthogonal.Constituent));
        Assert.Equal(new[] { 1, -1, 1, -1 }, four.Select(r => (int)r.Extension));
        var properSimilitude = OrdinaryCharacterSelector.GSOEven(2, witt, q % 4).Characters(limit: 64)
            .Items.Single(r => TwoPlanes(r.Orthogonal));
        Assert.Equal(GSOExtension.Induced, properSimilitude.Extension);
        var expected = witt == 1 ? (q + 1) * (q + 1) / 2 : (q * q + 1) / 2;
        foreach (var row in four)
        {
            Assert.Single(row.Restriction);
            Assert.Equal(properSimilitude.Degree, 2 * row.Degree);
            Assert.Equal(new BigInteger(expected), catalog.Representative(row.Id, q, []).Degree);
            Assert.Equal(BigInteger.One, catalog.Multiplicity(row.Id, q));
        }
        var spinor = rows.Where(r => r.Orthogonal.SpinorTwist && r.Degree == LaurentPolynomial.One).ToArray();
        Assert.Equal(new[] { 1, -1 }, spinor.Select(r => (int)r.Extension));
        Assert.Same(spinor[0].Orthogonal, spinor[1].Orthogonal);
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(spinor[0].Id, q, [0]));
    }

    [Fact]
    public void ReplayedRowsBindBothSOFramesAndKeepTheTwoReflectionMarks()
    {
        var catalog = OrdinaryCharacterSelector.OEven(2, qMod4: 3);
        var page = catalog.Characters(limit: 5);
        var rest = catalog.Characters(page.NextOffset!.Value, limit: 64);
        var row = rest.Items.Single(r => r.Orthogonal.Positive?.IsDegenerate == true && r.Orthogonal.Negative == null);
        Assert.Equal(OEvenExtension.Induced, row.Extension);
        Assert.Equal(new SOOrientation?[] { SOOrientation.Even, SOOrientation.Odd }, row.Restriction.Select(s => s.Orientation));
        Assert.Equal(2 * LaurentPolynomial.Variable, row.Degree);
        var proper = OrdinaryCharacterSelector.SOEven(2, qMod4: 3);
        foreach (var r in row.Restriction) Assert.Equal(BigInteger.One, proper.Multiplicity(r.Id, 3));

        var outer = catalog.ClassCatalog(determinantSign: -1, semisimpleOnly: true);
        var reflections = outer.ClassTypes.Where(c => c.Class is OEvenJordanClass.Outer
            { Positive.Rank: 1, Negative.Rank: 0 }).Select(c => catalog.Class(c.Id)).ToArray();
        Assert.Equal(new[] { 1, -1 }, reflections.Select(c => ((OEvenJordanClass.Outer)c.Class).NegativeDiscriminantSign));
        Assert.Throws<ArgumentException>(() => catalog.Character(reflections[0].Id));
        Assert.Throws<ArgumentException>(() => catalog.Character(row.Orthogonal.Id));
        Assert.Throws<ArgumentException>(() => catalog.Character(row.Id + "x"));
        var point = catalog.Representative(row.Id, 3, []);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.OEven(2, -1, 3).Representative(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.OEven(2).Representative(point));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.CharacterCount(9));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Multiplicity(row.Id, 15));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.OEven(1));
    }

    [Fact]
    public void LargePrimeCountsRemainIndependentOfTheMarkedCharacteristicLimit()
    {
        var q = (BigInteger.One << 61) - 1;
        var catalog = OrdinaryCharacterSelector.OEven(2, qMod4: 3);
        var first = Assert.Single(catalog.Characters(limit: 1).Items);
        Assert.True(catalog.Admits(q));
        Assert.False(catalog.Admits(9));
        Assert.False(catalog.Admits(8));
        Assert.Equal((q - 3) * (q - 5) / 8, catalog.Multiplicity(first.Id, q));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Representative(first.Id, q, [1, 2]));
    }

    [Fact]
    public void FirstTwelveSpacePageCountsUnorderedDistinctPairsWithoutEnumeratingTheField()
    {
        var catalog = OrdinaryCharacterSelector.OEven(6);
        var row = Assert.Single(catalog.Characters(limit: 1).Items);
        Assert.Equal(6, row.Orbits.Count);
        Assert.Equal(15, row.DistinctOrbitPairs.Count);
        Assert.Equal(BigInteger.Zero, catalog.Multiplicity(row.Id, 9));
        var q = BigInteger.Pow(3, 100);
        var available = (q - 3) / 2;
        var choose = BigInteger.One;
        for (var i = 0; i < 6; i++) choose = choose * (available - i) / (i + 1);
        Assert.Equal(choose, catalog.Multiplicity(row.Id, q));
        var point = catalog.Representative(row.Id, q, [1, 2, 3, 4, 5, 6]);
        Assert.Equal(OEvenExtension.Induced, point.Character.Extension);
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, q, [1, 2, 3, 4, 5, -1]));
    }
}
