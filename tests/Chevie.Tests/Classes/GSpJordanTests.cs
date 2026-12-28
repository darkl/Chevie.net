using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GSpJordanTests
{
    private sealed record Primary(string Name, int Degree, int Sign, int[] Partition, long FieldDegree, int? NormToDegree);
    private sealed record RootBlock(string Root, int Rank, string UnipotentLabel, int ReturnDegree, int[] Partition,
        int GeometricClassIndex, int ComponentRepresentative, string SimilitudePartner);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Entry(string Name, Primary[] Primary, RootBlock[] SelfDual, string[][] Orbit,
        JsonElement[][] TracePairs, Capacity[] Capacities, string[] Multiplicity, string[] Centralizer, string[] Size);
    private sealed record Catalog(int Dimension, string Branch, Entry[] Entries, string[][] Counts);
    private sealed record Mixed(int Dimension, string Branch, string Multiplier, Entry Entry);
    private sealed record Pool(string Branch, int Degree, int Sign, string[] Coefficients);
    private sealed record Count(int Dimension, string Branch, string[][] Values);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Mixed[] Samples, Pool[] Pools, Count[] Counts);
    private static readonly Fixture Data = Read<Fixture>("gsp-jordan.json").Single();
    private static MultiplierSquareClass Branch(string branch) => branch == "square" ?
        MultiplierSquareClass.Square : MultiplierSquareClass.Nonsquare;
    private static GSpRoot Root(string root) => Enum.Parse<GSpRoot>(root, ignoreCase: true);
    private static GSpClassCatalog CatalogFor(int dimension, string branch, string name = "mu") =>
        new(dimension, Branch(branch), new GSpMultiplier(name));

    public static TheoryData<int> Catalogs => new(Enumerable.Range(0, Data.Catalogs.Length));
    public static TheoryData<int> Pools => new(Enumerable.Range(0, Data.Pools.Length));

    [Theory]
    [MemberData(nameof(Catalogs))]
    public void CompleteCatalogMatchesOrderedSourceLabelsCoefficientsAndSizes(int index)
    {
        Assert.Equal("99d9c70a6a9c1b2b37bf02191a5955286cb2b61e", Data.Revision);
        var sample = Data.Catalogs[index];
        var catalog = CatalogFor(sample.Dimension, sample.Branch);
        var entries = catalog.ClassTypes.ToArray();
        Assert.Equal(sample.Entries.Length, entries.Length);
        Assert.Equal(entries.Length, entries.Select(e => e.TypeName).Distinct().Count());
        for (var i = 0; i < entries.Length; i++)
        {
            Check(sample.Entries[i], entries[i]);
            var input = sample.Entries[i];
            var selected = catalog.ClassInfo(
                input.Primary.Reverse().Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition.Reverse().ToArray())).ToArray(),
                input.SelfDual.Reverse().Select(p => new GSpSelfDualBlock(Root(p.Root), p.Rank, p.UnipotentLabel)).ToArray());
            Check(input, selected);
        }
        foreach (var c in sample.Counts)
        {
            var q = BigInteger.Parse(c[0]);
            Assert.Equal(BigInteger.Parse(c[1]), catalog.ClassCount(q));
            var realized = catalog.Specialize(q).ToArray();
            Assert.All(realized, c => Assert.True(c.ClassMultiplicity > 0));
            Assert.Equal(catalog.ClassCount(q), realized.Aggregate(BigInteger.Zero, (sum, c) => sum + c.ClassMultiplicity));
        }
        var total = entries.Aggregate(LaurentPolynomial.Zero, (sum, c) => sum + c.ClassMultiplicity * c.ClassSize);
        var variable = LaurentPolynomial.Variable;
        var order = variable.Pow(sample.Dimension * sample.Dimension / 4);
        for (var i = 1; i <= sample.Dimension / 2; i++) order *= variable.Pow(2 * i) - 1;
        // A fixed multiplier fiber has |Sp| elements, rather than |GSp|.
        Assert.Equal(order, total);
    }

    private static void Check(Entry expected, GSpJordanClass actual)
    {
        Assert.Equal(expected.Name, actual.TypeName);
        Assert.Equal(expected.Primary.Length, actual.Primary.Count);
        for (var i = 0; i < expected.Primary.Length; i++)
        {
            var e = expected.Primary[i];
            var a = actual.Primary[i];
            Assert.Equal((e.Name, e.Degree, e.Sign, e.FieldDegree, e.NormToDegree),
                (a.Name, a.Degree, a.Sign, a.FieldDegree, a.NormToDegree));
            Assert.Equal(e.Partition, a.Partition);
            var pair = a.TracePair();
            Assert.Equal(Power(expected.TracePairs[i][0]), pair.Element);
            var reciprocal = expected.TracePairs[i][1];
            var factors = reciprocal.GetProperty("kind").GetString() == "product" ?
                reciprocal.GetProperty("factors").EnumerateArray().ToArray() : [reciprocal];
            Assert.Equal(factors.Select(Power), pair.Reciprocal);
            Assert.Equal(e.Sign == -1 ? actual.Catalog.Multiplier : null, a.NormValue);
        }
        Assert.Equal(expected.SelfDual.Length, actual.SelfDual.Count);
        for (var i = 0; i < expected.SelfDual.Length; i++)
        {
            var e = expected.SelfDual[i];
            var a = actual.SelfDual[i];
            Assert.Equal((Root(e.Root), e.Rank, e.UnipotentLabel, e.ReturnDegree), (a.Root, a.Rank, a.UnipotentLabel, a.ReturnDegree));
            Assert.Equal(e.Partition, a.Partition);
            Assert.Equal((e.GeometricClassIndex, e.ComponentRepresentative, e.SimilitudePartner),
                (a.GeometricClassIndex, a.ComponentRepresentative, a.SimilitudePartner));
        }
        Assert.Equal(expected.Orbit.Length, actual.SimilitudeOrbit.Count);
        for (var i = 0; i < expected.Orbit.Length; i++) Assert.Equal(expected.Orbit[i], actual.SimilitudeOrbit[i]);
        Assert.Equal(expected.Capacities.Select(c => (c.Degree, c.Sign, c.Required, Polynomial(c.Available))), actual.OrbitCapacities);
        Assert.Equal(Polynomial(expected.Multiplicity), actual.ClassMultiplicity);
        Assert.Equal(Polynomial(expected.Centralizer), actual.CentralizerOrder);
        Assert.Equal(Polynomial(expected.Size), actual.ClassSize);
    }

    private static SpDeterminantPower Power(JsonElement expression)
    {
        var kind = expression.GetProperty("kind").GetString();
        if (kind == "power")
        {
            var basis = Power(expression.GetProperty("value"));
            return basis with { Exponent = expression.GetProperty("exponent").GetInt32() };
        }
        if (kind == "constant")
            return new(null, 1, 0, expression.GetProperty("value").GetInt32(), null, null, false, 1);
        Assert.Equal("eigenvalue", kind);
        return new(expression.GetProperty("name").GetString(), expression.GetProperty("degree").GetInt64(),
            0, null, null, null, false, 1);
    }

    [Theory]
    [MemberData(nameof(Pools))]
    public void ExactOrbitPoolPolynomialsMatchSource(int index)
    {
        var p = Data.Pools[index];
        Assert.Equal(Polynomial(p.Coefficients), CatalogFor(2, p.Branch).OrbitCount(p.Degree, p.Sign));
    }

    [Fact]
    public void MixedHigherRankProfilesReserveMultiplierNamesAndRetainRationalMarks()
    {
        foreach (var s in Data.Samples)
        {
            var c = CatalogFor(s.Dimension, s.Branch, s.Multiplier);
            var e = s.Entry;
            Check(e, c.ClassInfo(e.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
                e.SelfDual.Select(p => new GSpSelfDualBlock(Root(p.Root), p.Rank, p.UnipotentLabel)).ToArray()));
            Assert.Equal("rho", c.SquareRootName);
            Assert.Equal(s.Branch == "square" ? 1 : 2, c.SquareRootFieldDegree);
        }
        foreach (var s in Data.Counts)
        foreach (var pair in s.Values)
            Assert.Equal(BigInteger.Parse(pair[1]), CatalogFor(s.Dimension, s.Branch).ClassCount(BigInteger.Parse(pair[0])));
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(9)]
    [InlineData(25)]
    [InlineData(27)]
    public void RankOneAgreesWithGL2FixedDeterminantClassification(int q)
    {
        // GSp(2,q)=GL(2,q): scalar and Jordan classes occur only at square determinant.
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
        {
            var c = new GSpClassCatalog(2, branch);
            Assert.Equal(q + (branch == MultiplierSquareClass.Square ? 2 : 0), c.ClassCount(q));
            var entries = c.ClassTypes.ToArray();
            foreach (var e in entries)
            {
                var size = e.ClassSize.Evaluate(q);
                var expected = e.SelfDual.Count != 0 ?
                    e.SelfDual[0].Partition[0] == 1 ? 1 : q * q - 1 :
                    q * (q + e.Primary[0].Sign);
                Assert.Equal(new Rational(expected), size);
            }
        }
    }

    [Fact]
    public void CommonSimilitudePreservesRelativeSignsAndExchangedRationalForms()
    {
        var square = new GSpClassCatalog(4);
        var a = square.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 1, "2(11)"), new(GSpRoot.Minus, 1, "2(11)"));
        var b = square.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 1, "2(11)"), new(GSpRoot.Minus, 1, "2(2)"));
        var transported = square.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 1, "2(2)"), new(GSpRoot.Minus, 1, "2(2)"));
        Assert.Equal(a.TypeName, transported.TypeName);
        Assert.NotEqual(a.TypeName, b.TypeName);
        Assert.Equal(2, a.SimilitudeOrbit.Count);
        Assert.Equal(2, b.SimilitudeOrbit.Count);
        var q = LaurentPolynomial.Variable;
        Assert.Equal((q - 1) * 2 * q.Pow(2), a.CentralizerOrder);
        Assert.Equal(a.CentralizerOrder, b.CentralizerOrder);
        var nonsquare = new GSpClassCatalog(4, MultiplierSquareClass.Nonsquare);
        var first = nonsquare.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Exchanged, 1, "2(11)"));
        var second = nonsquare.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Exchanged, 1, "2(2)"));
        Assert.NotEqual(first.TypeName, second.TypeName);
        Assert.Single(first.SimilitudeOrbit);
        Assert.Equal(first.SelfDual[0].UnipotentLabel, first.SelfDual[0].SimilitudePartner);
        Assert.Equal((q - 1) * 2 * q.Pow(2), first.CentralizerOrder);
        Assert.Equal(first.ClassSize, second.ClassSize);
    }

    [Fact]
    public void MultiplierOneMatchesTheExistingUnipotentFactories()
    {
        var catalog = new GSpClassCatalog(4, multiplier: GSpMultiplier.One);
        var table = GreenTable.GSp(4);
        Assert.Null(catalog.SquareRootName);
        string[] labels = ["22(11)", "22(2)", "1111", "211(11)", "4(11)"];
        for (var i = 0; i < labels.Length; i++)
        {
            var c = catalog.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 2, labels[i]));
            Assert.Equal(table.ClassSizes[i], c.ClassSize);
            Assert.Equal(LaurentPolynomial.One, c.ClassMultiplicity);
        }
        var orbit = new GSpClassCatalog(2, multiplier: GSpMultiplier.One).ClassInfo([new(1, -1, 1)]).Primary[0];
        Assert.Single(orbit.TracePair().Reciprocal);
        var minus = new GSpClassCatalog(2, multiplier: GSpMultiplier.MinusOne).ClassInfo([new(1, -1, 1)]).Primary[0];
        Assert.Equal(-1, minus.TracePair().Reciprocal[0].Root);
    }

    [Fact]
    public void FieldBranchesCapacitiesAndArbitraryPrecisionAreSeparateFromRealizations()
    {
        var square = new GSpClassCatalog(2, multiplier: GSpMultiplier.MinusOne);
        var nonsquare = new GSpClassCatalog(2, MultiplierSquareClass.Nonsquare, GSpMultiplier.MinusOne);
        Assert.Equal(11, square.ClassCount(9));
        Assert.Equal(27, nonsquare.ClassCount(27));
        Assert.Throws<ArgumentException>(() => square.ClassCount(3));
        Assert.Throws<ArgumentException>(() => nonsquare.ClassCount(9));
        foreach (var q in new[] { 1, 2, 4, 6, 15 })
            Assert.Throws<ArgumentOutOfRangeException>(() => new GSpClassCatalog(2).ClassCount(q));
        var repeated = new GSpClassCatalog(4).ClassInfo([new(1, 1, 1), new(1, 1, 1)]);
        Assert.Equal(BigInteger.Zero, repeated.Multiplicity(3));
        Assert.Equal(BigInteger.Zero, repeated.Multiplicity(5));
        Assert.Equal(BigInteger.One, repeated.Multiplicity(7));
        var huge = BigInteger.Pow(3, 100);
        Assert.Equal(huge + 2, new GSpClassCatalog(2).ClassCount(huge));
        Assert.Equal(huge, new GSpClassCatalog(2, MultiplierSquareClass.Nonsquare).ClassCount(huge));
        Assert.Equal(100, new GSpClassCatalog(200).ClassTypes.First().Primary.Count);
    }

    [Fact]
    public void CopiesInputsAndRejectsIncompatibleRootsAndDimensions()
    {
        SpPrimary[] primary = [new(1, -1, 1)];
        GSpSelfDualBlock[] blocks = [new(GSpRoot.Plus, 1, "2(2)")];
        var catalog = new GSpClassCatalog(4);
        var c = catalog.ClassInfo(primary, blocks);
        primary[0] = new(1, 1, 1);
        blocks[0] = new(GSpRoot.Minus, 1, "11");
        Assert.Equal(-1, c.Primary[0].Sign);
        Assert.Equal(GSpRoot.Plus, c.SelfDual[0].Root);
        Assert.Throws<NotSupportedException>(() => ((IList<string>)c.SimilitudeOrbit[0])[0] = "11");
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSpClassCatalog(3));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSpClassCatalog(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSpClassCatalog(2, (MultiplierSquareClass)12));
        Assert.Throws<ArgumentException>(() => new GSpClassCatalog(4).ClassInfo([], new GSpSelfDualBlock(GSpRoot.Exchanged, 1, "11")));
        Assert.Throws<ArgumentException>(() => new GSpClassCatalog(4, MultiplierSquareClass.Nonsquare).ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 2, "1111")));
        Assert.Throws<ArgumentException>(() => new GSpClassCatalog(4).ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 1, "11"), new(GSpRoot.Plus, 1, "11")));
        Assert.Throws<ArgumentException>(() => catalog.ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 1, "11")));
        Assert.Throws<ArgumentException>(() => new GSpClassCatalog(2, MultiplierSquareClass.Nonsquare, GSpMultiplier.One));
        Assert.Throws<ArgumentException>(() => new GSpMultiplier("bad mark"));
        Assert.Equal("rho_root", new GSpClassCatalog(2, multiplier: new("rho")).SquareRootName);
    }
}
