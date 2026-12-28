using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpCharacteristicTwoCatalogTests
{
    private sealed record Slot(int Degree, int Sign, int[] Partition);
    private sealed record Rooted(string Root, int Rank, string UnipotentLabel);
    private sealed record Profile(Slot[] Primary, Rooted[] SelfDual);
    private sealed record Block(int Rank, string UnipotentLabel, int[] Partition, int GeometricClassIndex,
        int ComponentRepresentative, string SimilitudePartner, int[] EpsilonZeroParts);
    private sealed record Primary(string Name, long FieldDegree, int? NormToDegree);
    private sealed record Native(string Name, Profile Profile, Block[] SelfDual, string[] Multiplicity,
        string[] Centralizer, Primary[] Primary);
    private sealed record Input(string Name, long? FieldDegree, string[]? Modulus);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Entry(string Id, string Label, JsonElement[] Marks, JsonElement Domain,
        Input[] Inputs, Capacity[] Capacities, string[] Multiplicity, string[] Counts, string[]? Degree, Native? Native);
    private sealed record Pool(int Degree, int Sign, string[] Available);
    private sealed record Catalog(int Rank, string[] Fields, Pool[] Pools, Entry[] Rows, Entry[] Columns,
        string[] ClassCounts, string[] RowCounts);
    private sealed record Mixed(int Rank, string Name, Profile Profile, Block[] SelfDual, string[] Multiplicity,
        string[] Centralizer, Primary[] Primary, string[] Counts);
    private sealed record Fixture(string Revision, string[] Fields, Catalog[] Catalogs, Mixed[] Mixed);
    private static readonly Fixture Data = Read<Fixture>("sp-characteristic-two-catalog.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedRowsClassesAndExactCharacteristicTwoMetadataMatchPinnedSource(int index)
    {
        Assert.Equal("3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6", Data.Revision);
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(test.Rank);
        var rows = selector.Characters(limit: 10000);
        var columns = selector.Classes(limit: 10000);
        Assert.Null(rows.NextOffset); Assert.Null(columns.NextOffset);
        Assert.Equal(test.Rows.Length, rows.Items.Count); Assert.Equal(test.Columns.Length, columns.Items.Count);
        Assert.Equal(rows.Items.Count, rows.Items.Select(r => r.Id).Distinct().Count());
        Assert.Equal(columns.Items.Count, columns.Items.Select(c => c.Id).Distinct().Count());
        foreach (var (expected, row) in test.Rows.Zip(rows.Items))
        {
            Assert.Equal((expected.Id, expected.Label), (row.Id, row.Label));
            Assert.Same(row, selector.Character(row.Id));
            Assert.Equal(Polynomial(expected.Degree!), row.Degree);
            CheckFamily(expected, row, selector.Multiplicity, test.Fields);
            Assert.Equal(expected.Inputs.Select(i => (i.Name, Polynomial(i.Modulus!))), row.Inputs);
            var positive = expected.Marks[0].GetProperty("positive").Deserialize<int[][]>()!;
            Assert.Equal(positive[0], row.PositiveSymbol.Upper); Assert.Equal(positive[1], row.PositiveSymbol.Lower);
            Assert.Empty(expected.Marks[0].GetProperty("negative").Deserialize<int[][]>()!);
        }
        foreach (var (expected, column) in test.Columns.Zip(columns.Items))
        {
            Assert.Equal((expected.Id, expected.Label), (column.Id, column.Label));
            Assert.Same(column, selector.Class(column.Id));
            CheckFamily(expected, column, selector.Multiplicity, test.Fields);
            Assert.Equal(expected.Inputs.Select(i => (i.Name, i.FieldDegree!.Value)), column.Inputs);
            CheckNative(expected.Native!, column.Class);
            Assert.Equal(column.Class.CentralizerOrder, column.CentralizerOrder);
            Assert.Equal(selector.GroupOrder, column.ClassSize * column.CentralizerOrder);
            var supplied = selector.ClassCatalog.ClassInfo(
                column.Class.Primary.Select(p => p.Block).Reverse().ToArray(), column.Class.SelfDual);
            Assert.Equal(column.Class.TypeName, supplied.TypeName);
        }
        foreach (var pool in test.Pools)
            Assert.Equal(Polynomial(pool.Available), selector.ClassCatalog.OrbitCount(pool.Degree, pool.Sign));
        for (var i = 0; i < test.Fields.Length; i++)
        {
            var q = BigInteger.Parse(test.Fields[i]);
            Assert.True(selector.Admits(q));
            Assert.Equal(BigInteger.Parse(test.ClassCounts[i]), selector.ClassCount(q));
            Assert.Equal(BigInteger.Parse(test.RowCounts[i]), selector.CharacterCount(q));
            Assert.Equal(selector.ClassCount(q), selector.CharacterCount(q));
            Assert.Equal(selector.ClassCount(q), selector.ClassCatalog.Specialize(q).Aggregate(BigInteger.Zero,
                (sum, p) => sum + p.Multiplicity));
        }
    }

    [Fact]
    public void MixedAndRepeatedProfilesRetainEpsilonAndRationalComponents()
    {
        foreach (var expected in Data.Mixed)
        {
            var catalog = new SpCharacteristicTwoClassCatalog(2 * expected.Rank);
            var block = expected.SelfDual.SingleOrDefault();
            var label = catalog.ClassInfo(expected.Profile.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
                block == null ? null : new SpCharacteristicTwoBlock(block.Rank, block.UnipotentLabel));
            CheckNative(new(expected.Name, expected.Profile, expected.SelfDual, expected.Multiplicity,
                expected.Centralizer, expected.Primary), label);
            for (var i = 0; i < Data.Fields.Length; i++)
                Assert.Equal(BigInteger.Parse(expected.Counts[i]), label.Multiplicity(BigInteger.Parse(Data.Fields[i])));
        }
    }

    private static void CheckNative(Native expected, SpCharacteristicTwoJordanClass label)
    {
        Assert.Equal(expected.Name, label.TypeName);
        Assert.Equal(Polynomial(expected.Multiplicity), label.ClassMultiplicity);
        Assert.Equal(Polynomial(expected.Centralizer), label.CentralizerOrder);
        Assert.Equal(expected.Primary.Select(p => p.Name), label.Primary.Select(p => p.Orbit));
        Assert.Equal(expected.Profile.Primary.Select(p => (p.Degree, p.Sign)), label.Primary.Select(p => (p.Block.Degree, p.Block.Sign)));
        foreach (var (a, b) in expected.Profile.Primary.Zip(label.Primary)) Assert.Equal(a.Partition, b.Block.Partition);
        Assert.Equal(expected.Primary.Select(p => (p.FieldDegree, p.NormToDegree)),
            label.Primary.Select(p => (p.Block.FieldDegree, p.Block.NormToDegree)));
        if (expected.SelfDual.Length == 0) Assert.Null(label.SelfDual);
        else
        {
            var a = Assert.Single(expected.SelfDual);
            var b = label.SelfDual!;
            Assert.Equal((a.Rank, a.UnipotentLabel, a.GeometricClassIndex, a.ComponentRepresentative),
                (b.Rank, b.UnipotentLabel, b.GeometricClassIndex, b.ComponentRepresentative));
            Assert.Equal(a.Partition, b.Partition);
            Assert.Equal(a.EpsilonZeroParts, b.EpsilonZeroParts);
            Assert.Equal(a.SimilitudePartner, b.SimilitudePartner);
        }
    }

    private static void CheckFamily(Entry expected, ReciprocalFamily actual,
        Func<string, BigInteger, BigInteger> count, string[] fields)
    {
        Assert.Equal(Polynomial(expected.Multiplicity), actual.Multiplicity);
        Assert.Equal(expected.Capacities.Length, actual.Capacities.Count);
        foreach (var (a, b) in expected.Capacities.Zip(actual.Capacities))
        {
            Assert.Equal((a.Degree, a.Sign, a.Required), (b.Degree, b.Sign, b.Required));
            Assert.Equal(Polynomial(a.Available), b.Available);
        }
        var slots = expected.Domain.GetProperty("slots").EnumerateArray().Select(s => new Slot(
            s.GetProperty("degree").GetInt32(), s.GetProperty("sign").GetInt32(),
            s.GetProperty("partition").Deserialize<int[]>()!)).ToArray();
        Assert.Equal(slots.Select(s => (s.Degree, s.Sign)), actual.Orbits.Select(o => (o.Degree, o.Sign)));
        foreach (var (a, b) in slots.Zip(actual.Orbits)) Assert.Equal(a.Partition, b.Partition);
        for (var i = 0; i < fields.Length; i++)
            Assert.Equal(BigInteger.Parse(expected.Counts[i]), count(actual.Id, BigInteger.Parse(fields[i])));
    }
}
