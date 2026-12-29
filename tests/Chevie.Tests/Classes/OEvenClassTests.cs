using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class OEvenClassTests
{
    private sealed record Block(int Rank, string Label, int[] Partition, string? Form, int? DiscriminantSign);
    private sealed record Mark(int Component, Block? PlusOne, Block? MinusOne, string? Orientation,
        string[][]? Representatives, bool Fused);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Input(string Name, long Degree);
    private sealed record Primary(SpTorusFixture.Factor[] Slots, Input[] Inputs, string[] Multiplicity,
        Capacity[] Capacities, string[] Counts);
    private sealed record Order(string[] Centralizer, string[] Size);
    private sealed record Entry(string Suffix, string Label, int Mark, int Primary, int Order);
    private sealed record Catalog(int Rank, int Witt, int Residue, string[] Fields, string Prefix,
        string[] GroupOrder, Entry[] Entries);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Mark[] Marks, Primary[] Primary, Order[] Orders);
    private static readonly Fixture Oracle = Read<Fixture>("o-even-classes.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactOrderedClassesRetainBothComponentsAndAllRationalMarks(int index)
    {
        Assert.Equal("74606d63e64ec9fba7da38d7e88b0ff3bd4156cd", Oracle.Revision);
        var s = Oracle.Catalogs[index];
        var catalog = new OEvenClassCatalog(2 * s.Rank, s.Witt, s.Residue);
        Assert.Equal(Polynomial(s.GroupOrder), catalog.GroupOrder);
        var page = catalog.Classes(limit: s.Entries.Length);
        Assert.Null(page.NextOffset);
        Assert.Equal(s.Entries.Length, page.Items.Count);
        var mass = new[] { LaurentPolynomial.Zero, LaurentPolynomial.Zero };
        var count = LaurentPolynomial.Zero;
        var sizes = s.Fields.Select(BigInteger.Parse).ToArray();
        foreach (var (e, family) in s.Entries.Zip(page.Items))
        {
            Assert.Equal((s.Prefix + e.Suffix, e.Label), (family.Id, family.Label));
            Assert.Same(family, catalog.Class(family.Id));
            var c = family.Class;
            var mark = Oracle.Marks[e.Mark];
            var data = Oracle.Primary[e.Primary];
            var order = Oracle.Orders[e.Order];
            Assert.Equal(mark.Component, c.DeterminantSign);
            Assert.Equal(Polynomial(data.Multiplicity), family.Multiplicity);
            Assert.Equal(Polynomial(order.Centralizer), c.CentralizerOrder);
            Assert.Equal(Polynomial(order.Size), c.ClassSize);
            Assert.Equal(catalog.GroupOrder, c.CentralizerOrder * c.ClassSize);
            Assert.Equal(data.Inputs.Select(x => (x.Name, x.Degree)), c.Inputs);
            Assert.Equal(data.Capacities.Select(x => (x.Degree, x.Sign, x.Required, Polynomial(x.Available))),
                c.OrbitCapacities);
            Assert.Equal(data.Slots.Length, c.Orbits.Count);
            foreach (var (slot, orbit) in data.Slots.Zip(c.Orbits))
            {
                Assert.Equal((slot.Degree, slot.Sign), (orbit.Degree, orbit.Sign));
                Assert.Equal(slot.Partition, orbit.Partition);
            }
            Assert.Equal(data.Inputs.Select(x =>
            {
                var root = new SpDeterminantPower(x.Name, x.Degree, 0, null, null, null, false, 1);
                return (root, root with { Exponent = -1 });
            }), c.TracePairs);
            CheckMarks(c, mark);
            count += family.Multiplicity;
            mass[mark.Component == 1 ? 0 : 1] += family.Multiplicity * c.ClassSize;
        }
        Assert.All(mass, component => Assert.Equal(catalog.GroupOrder, 2 * component));
        Assert.Equal(count, catalog.ClassCountFormula);
        for (var i = 0; i < sizes.Length; i++)
        {
            var expected = s.Entries.Select(e => (Id: s.Prefix + e.Suffix,
                Count: BigInteger.Parse(Oracle.Primary[e.Primary].Counts[i]))).Where(e => e.Count > 0).ToArray();
            Assert.Equal(expected, catalog.Specialize(sizes[i]).Select(e => (e.Family.Id, e.ClassMultiplicity)));
            Assert.Equal(expected.Aggregate(BigInteger.Zero, (sum, e) => sum + e.Count), catalog.ClassCount(sizes[i]));
        }
    }

    private static void CheckMarks(OEvenJordanClass c, Mark m)
    {
        if (m.Component == 1)
        {
            var proper = Assert.IsType<OEvenJordanClass.Proper>(c);
            var first = proper.Canonical;
            Assert.Equal(m.Orientation, first.Orientation.ToString().ToLowerInvariant());
            Assert.Equal(m.Fused, proper.FusedOrientations);
            Assert.Equal(m.Fused ? 2 : 1, proper.ConnectedClasses.Count);
            if (m.Fused) Assert.Equal(SOOrientation.Odd, proper.ConnectedClasses[1].Orientation);
            CheckEven(m.PlusOne, first.Positive);
            CheckEven(m.MinusOne, first.Negative);
            Assert.Equal(m.Representatives!.Length, proper.Representatives.Count);
            foreach (var (a, b) in m.Representatives.Zip(proper.Representatives)) Assert.Equal(a, b);
        }
        else
        {
            var outer = Assert.IsType<OEvenJordanClass.Outer>(c);
            CheckOdd(m.PlusOne!, outer.Positive, outer.PositiveDiscriminantSign);
            CheckOdd(m.MinusOne!, outer.Negative, outer.NegativeDiscriminantSign);
        }
    }

    private static void CheckEven(Block? expected, SOEvenBlock? actual)
    {
        if (expected == null) { Assert.Null(actual); return; }
        Assert.NotNull(actual);
        Assert.Equal((expected.Rank, expected.Form == "split" ? 1 : -1, expected.Label),
            (actual.Rank, actual.WittSign, actual.UnipotentLabel));
        Assert.Equal(expected.Partition, actual.Partition);
    }

    private static void CheckOdd(Block expected, SOOddBlock actual, int sign)
    {
        Assert.Equal((expected.Rank, expected.Label), (actual.Rank, actual.UnipotentLabel));
        Assert.Equal(expected.DiscriminantSign, sign);
        Assert.Equal(expected.Partition, actual.Partition);
    }
}
