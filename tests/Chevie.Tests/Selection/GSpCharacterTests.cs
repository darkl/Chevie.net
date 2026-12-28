using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GSpCharacterTests
{
    private sealed record Slot(int Degree, int Sign, int[] Partition, int? MultiplierPower);
    private sealed record Negative(int Rank, int Sign, bool Degenerate);
    private sealed record Input(string Name, string[] Modulus);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Sample(int Index, string Id, string Label, Slot[] Slots, int[][] Positive, int[][] Negative,
        Negative? NegativeDomain, string[] Offset, int[] Weights, int TwistStabilizer, Input[] Inputs,
        Capacity[] Capacities, string[] Multiplicity, string[] Degree, string[][] Counts);
    private sealed record Catalog(int Rank, int QMod4, int Count, Sample[] Entries, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs);
    private static readonly Fixture Data = Read<Fixture>("gsp-characters.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeOrderedMetadataDegreesAndReplayIdsMatchSource(int index)
    {
        Assert.Equal("99d9c70a6a9c1b2b37bf02191a5955286cb2b61e", Data.Revision);
        var test = Data.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.GSp(test.Rank, test.QMod4);
        var page = catalog.Characters(limit: 10000);
        Assert.Null(page.NextOffset);
        Assert.Equal(test.Count, page.Items.Count);
        Assert.Equal(page.Items.Count, page.Items.Select(f => f.Id).Distinct().Count());
        Assert.Equal(2 * test.Rank, catalog.Dimension);
        Assert.Equal(test.QMod4, catalog.QMod4);
        foreach (var s in test.Entries)
        {
            var row = page.Items[s.Index];
            Assert.Equal((s.Id, s.Label), (row.Id, row.Label));
            Assert.Same(row, catalog.Character(s.Id));
            Assert.Equal(s.Positive[0], row.PositiveSymbol.Upper);
            Assert.Equal(s.Positive[1], row.PositiveSymbol.Lower);
            if (s.NegativeDomain is { } negative)
            {
                Assert.NotNull(row.NegativeSymbol);
                Assert.Equal(s.Negative[0], row.NegativeSymbol.Upper);
                Assert.Equal(s.Negative[1], row.NegativeSymbol.Lower);
                Assert.Equal(negative.Rank, row.NegativeSymbol.Rank);
                Assert.Equal(negative.Sign, row.NegativeWittSign);
                Assert.Equal(negative.Degenerate, row.NegativeIsDegenerate);
            }
            else Assert.Null(row.NegativeSymbol);
            Assert.Equal(s.TwistStabilizer, row.TwistStabilizer);
            Assert.Equal(s.Weights, row.ScalarWeights);
            Assert.Equal(Polynomial(s.Offset), row.ScalarOffset);
            Assert.Equal(s.Slots.Length, row.Orbits.Count);
            for (var i = 0; i < s.Slots.Length; i++)
            {
                var orbit = row.Orbits[i];
                var expected = s.Slots[i];
                Assert.Equal(("k" + (i + 1), expected.Degree, expected.Sign), (orbit.Name, orbit.Degree, orbit.Sign));
                Assert.Equal(expected.Partition, orbit.Partition);
                Assert.Equal(expected.MultiplierPower, row.MultiplierPowers[i]);
            }
            Assert.Equal(s.Inputs.Select(i => (i.Name, Polynomial(i.Modulus))), row.Inputs);
            Assert.Equal(s.Capacities.Select(c => (c.Degree, c.Sign, c.Required, Polynomial(c.Available))), row.Capacities);
            Assert.Equal(Polynomial(s.Multiplicity), row.Multiplicity);
            Assert.Equal(Polynomial(s.Degree), row.Degree);
            Assert.Equal("omega", row.Inputs[^1].Name);
            foreach (var pair in s.Counts)
                Assert.Equal(BigInteger.Parse(pair[1]), catalog.Multiplicity(row.Id, BigInteger.Parse(pair[0])));
        }
        foreach (var pair in test.Totals)
        {
            var q = BigInteger.Parse(pair[0]);
            Assert.True(catalog.Admits(q));
            Assert.Equal(BigInteger.Parse(pair[1]), catalog.CharacterCount(q));
            var square = catalog.ClassCatalog(MultiplierSquareClass.Square).ClassCount(q);
            var nonsquare = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare).ClassCount(q);
            Assert.Equal(BigInteger.Parse(pair[2]), (q - 1) * (square + nonsquare) / 2);
        }
        Assert.Equal(page.Items[0].Id, catalog.Characters(limit: 1).Items[0].Id);
        Assert.Null(catalog.Characters(test.Count - 1, 1).NextOffset);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    public void PolynomialDegreeMassAndClassInventoryAreComplete(int rank)
    {
        var catalog = OrdinaryCharacterSelector.GSp(rank);
        var rows = catalog.Characters(limit: 10000).Items;
        var mass = rows.Aggregate(LaurentPolynomial.Zero, (sum, row) =>
            sum + row.Multiplicity * row.Degree * row.Degree);
        Assert.Equal(catalog.GroupOrder, mass);
        var characters = rows.Aggregate(LaurentPolynomial.Zero, (sum, row) => sum + row.Multiplicity);
        var square = catalog.ClassCatalog(MultiplierSquareClass.Square).ClassTypes.Aggregate(LaurentPolynomial.Zero,
            (sum, c) => sum + c.ClassMultiplicity);
        var nonsquare = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare).ClassTypes.Aggregate(LaurentPolynomial.Zero,
            (sum, c) => sum + c.ClassMultiplicity);
        Assert.Equal((LaurentPolynomial.Variable - 1) * new Rational(1, 2) * (square + nonsquare), characters);
    }

    [Fact]
    public void GL2ClassificationGivesTheFourIndependentDegreeFamilies()
    {
        var q = LaurentPolynomial.Variable;
        var catalog = OrdinaryCharacterSelector.GSp(1, 3);
        var byDegree = catalog.Characters().Items.GroupBy(r => r.Degree)
            .ToDictionary(g => g.Key, g => g.Aggregate(LaurentPolynomial.Zero, (sum, r) => sum + r.Multiplicity));
        Assert.Equal(4, byDegree.Count);
        Assert.Equal(q - 1, byDegree[LaurentPolynomial.One]);
        Assert.Equal(q - 1, byDegree[q]);
        Assert.Equal(new Rational(1, 2) * (q - 1) * (q - 2), byDegree[q + 1]);
        Assert.Equal(new Rational(1, 2) * q * (q - 1), byDegree[q - 1]);
        foreach (var size in new[] { 3, 7, 27 }) Assert.Equal(size * size - 1, catalog.CharacterCount(size));
        var branch = OrdinaryCharacterSelector.GSp(1, 1);
        foreach (var size in new[] { 5, 9, 25 }) Assert.Equal(size * size - 1, branch.CharacterCount(size));
    }

    [Fact]
    public void CliffordStabilizersRetainPlaneWittMarksAndTheDegenerateFork()
    {
        var q = LaurentPolynomial.Variable;
        var plane = OrdinaryCharacterSelector.GSp(1, 3).Characters().Items
            .Where(r => r.NegativeSymbol != null).ToArray();
        Assert.Equal(new[] { 1, -1 }, plane.Select(r => r.NegativeWittSign!.Value));
        Assert.NotEqual(plane[0].Id, plane[1].Id);
        Assert.All(plane, r =>
        {
            Assert.Equal(2, r.TwistStabilizer);
            Assert.Equal((q - 1) * new Rational(1, 2), r.Inputs.Single().Modulus);
            Assert.Equal(r.Inputs.Single().Modulus, r.Multiplicity);
        });
        Assert.Equal(q + 1, plane[0].Degree);
        Assert.Equal(q - 1, plane[1].Degree);
        Assert.Equal(LaurentPolynomial.One, plane[1].ScalarOffset - plane[0].ScalarOffset);
        var fork = OrdinaryCharacterSelector.GSp(2).Characters(limit: 1000).Items
            .Single(r => r.NegativeSymbol?.Rank == 2 && r.NegativeIsDegenerate);
        Assert.Equal(1, fork.TwistStabilizer);
        Assert.Equal(q - 1, fork.Inputs.Single().Modulus);
        Assert.Equal(q * (q.Pow(2) + 1), fork.Degree);
    }

    [Fact]
    public void FreeAndMultiplierMarksAreValidatedWithoutCyclotomicLimits()
    {
        var catalog = OrdinaryCharacterSelector.GSp(1, 3);
        var split = catalog.Characters().Items[0];
        var norm = catalog.Characters().Items[1];
        catalog.ValidateParameters(split.Id, 7, [1, 0]);
        catalog.ValidateParameters(norm.Id, 7, [1, -3]);
        Assert.Equal(new int?[] { 1 }, norm.MultiplierPowers);
        Assert.Equal(new int?[] { null }, split.MultiplierPowers);
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(split.Id, 7, [0, 1]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(split.Id, 7, [3, 1]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(norm.Id, 7, [1]));
        var pair = OrdinaryCharacterSelector.GSp(2, 3);
        var both = pair.Characters(limit: 1).Items.Single();
        pair.ValidateParameters(both.Id, 7, [1, 2, 0]);
        Assert.Throws<ArgumentException>(() => pair.ValidateParameters(both.Id, 7, [1, 5, 0]));
        var huge = BigInteger.Pow(3, 100);
        var large = OrdinaryCharacterSelector.GSp(1, 1);
        Assert.Equal(huge * huge - 1, large.CharacterCount(huge));
        large.ValidateParameters(large.Characters(limit: 1).Items[0].Id, huge, [1, 0]);
        Assert.Single(OrdinaryCharacterSelector.GSp(100).Characters(limit: 1).Items);
    }

    [Fact]
    public void BranchScopePagingAndImmutableMetadataHaveExplicitGuards()
    {
        var catalog = OrdinaryCharacterSelector.GSp(2, 3);
        var row = catalog.Characters(limit: 1).Items.Single();
        Assert.False(catalog.Admits(9));
        Assert.True(catalog.Admits(27));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Multiplicity(row.Id, 9));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSp(2, 1).Character(row.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSp(1, 3).Character(row.Id));
        Assert.Throws<ArgumentException>(() => catalog.Character(row.Id + "x"));
        Assert.Throws<ArgumentException>(() => catalog.Character(row.Id.Replace("/character/", "/class/")));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Characters(-1));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Characters(limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSpCharacterCatalog(3));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.GSp(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.GSp(2, 2));
        Assert.Throws<NotSupportedException>(() => ((IList<int>)row.ScalarWeights)[0] = 8);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)row.Orbits[0].Partition)[0] = 8);
    }
}
