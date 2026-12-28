using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GOClassTests
{
    private sealed record Block(int Rank, string? Form, string UnipotentLabel, int[] Partition, string[] Labels)
    {
        internal SOEvenBlock Even() => new(Rank, Form == "split" ? 1 : -1, UnipotentLabel);
        internal SOOddBlock Odd() => new(Rank, UnipotentLabel);
    }
    private sealed record Mark(string Kind, Block? PlusOne, Block? MinusOne, Block? Exchanged,
        string[]? Orientations, int MinusDiscriminant, int PositiveDiscriminant);
    private sealed record Profile(string Kind, SpTorusFixture.Factor[] Primary, int ScalarOrder,
        Block? PlusOne, Block? MinusOne, string? ReturnLabel, int MinusDiscriminant);
    private sealed record Input(string Name, long Degree);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Point(string FieldSize, Dictionary<string, string> Eigenvalues);
    private sealed record Entry(string Id, string Label, string Name, Profile Profile, int Component,
        string Branch, bool Semisimple, bool SelfDualFixed, Mark[] Marks, string[][] Representatives,
        string? Orientation, bool Fused, Input[] Input, string[] Multiplicity, string[] FixedMultiplicity,
        string[] ScalarFiber, string[] Centralizer, string[] ClassSize, Capacity[] Capacities, string[] Counts, Point[] Points);
    private sealed record Total(string Branch, int Component, string[] Counts);
    private sealed record Catalog(int Rank, int Witt, int Residue, string[] Fields, string[] Order, Entry[] Entries, Total[] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs);
    private static readonly Fixture Oracle = Read<Fixture>("go-classes.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesExactNativeFamiliesCountsCentralizersAndAllFourMarkedCharts(int index)
    {
        Assert.Equal("8848596b37af839c6717847dd3969cdbbea87f59", Oracle.Revision);
        var sample = Oracle.Catalogs[index];
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
        {
            var catalog = new GOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue);
            Assert.Equal(Polynomial(sample.Order), catalog.GroupOrder);
            var expected = sample.Entries.Where(e => e.Branch == Branch(branch)).ToArray();
            var actual = catalog.ClassTypes.ToArray();
            Assert.Equal(expected.Select(e => e.Id), actual.Select(c => c.Id));
            Assert.Equal(actual.Select(c => c.Id), catalog.Classes(limit: actual.Length).Items.Select(c => c.Id));
            Assert.Null(catalog.Classes(limit: actual.Length).NextOffset);
            foreach (var (e, family) in expected.Zip(actual))
            {
                var c = family.Class;
                Assert.Equal(e.Label, family.Label);
                Assert.Equal(e.Name, c.TypeName);
                Assert.Equal(e.Component, c.DeterminantSign);
                Assert.Equal(e.Profile.ScalarOrder, c.ScalarOrder);
                Assert.Equal(e.SelfDualFixed, c.SelfDualFixed);
                Assert.Equal(e.Semisimple, c.IsSemisimple);
                Assert.Equal(e.Fused, c.FusedOrientations);
                Assert.Equal(e.Orientation, c.Orientation?.ToString().ToLowerInvariant());
                Assert.Equal(Polynomial(e.Multiplicity), family.Multiplicity);
                Assert.Equal(Polynomial(e.FixedMultiplicity), c.ClassMultiplicity);
                Assert.Equal(Polynomial(e.ScalarFiber), c.ScalarFiber);
                Assert.Equal(Polynomial(e.Centralizer), c.CentralizerOrder);
                Assert.Equal(Polynomial(e.ClassSize), c.ClassSize);
                Assert.Equal(catalog.GroupOrder, c.CentralizerOrder * c.ClassSize);
                Assert.Equal(e.Input.Select(i => (i.Name, i.Degree)), c.Inputs);
                Assert.Equal(e.Capacities.Select(p => (p.Degree, p.Sign, p.Required, Polynomial(p.Available))), c.OrbitCapacities);
                Assert.Equal(e.Representatives.Select(r => string.Join("|", r)),
                    c.Representatives.Select(r => string.Join("|", r)));
                Assert.Equal(e.Marks.Length, c.RationalMarks.Count);
                foreach (var (a, b) in e.Marks.Zip(c.RationalMarks)) Same(a, b);
                var parts = e.Profile.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray();
                var roundTrip = e.Profile.Kind switch
                {
                    "square" => catalog.ClassInfo(parts, e.Profile.PlusOne?.Even(), e.Profile.MinusOne?.Even(), e.Profile.ScalarOrder),
                    "square-outer" => catalog.ClassInfo(parts, e.Profile.PlusOne!.Odd(), e.Profile.MinusOne!.Odd(),
                        e.Profile.MinusDiscriminant, e.Profile.ScalarOrder),
                    "nonsquare" => catalog.ClassInfo(parts, (c.RationalMarks[0] as GOClassMark.Nonsquare)!.Exchanged, e.Profile.ScalarOrder),
                    "nonsquare-outer" => catalog.ClassInfo(parts, ((GOClassMark.NonsquareOuter)c.RationalMarks[0]).Exchanged, e.Profile.ScalarOrder),
                    _ => throw new InvalidOperationException("Unknown source chart.")
                };
                Assert.Equal(c.TypeName, roundTrip.TypeName);
                Assert.Equal(c.TypeName, catalog.Class(e.Id).Class.TypeName);
                foreach (var (q, count) in sample.Fields.Zip(e.Counts))
                {
                    Assert.Equal(BigInteger.Parse(count), c.Multiplicity(BigInteger.Parse(q)));
                    Assert.Equal(BigInteger.Parse(count) > 0, c.ClassExists(BigInteger.Parse(q)));
                }
            }
            Assert.Equal(actual.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Class.ClassMultiplicity), catalog.ClassCountFormula);
            foreach (var component in new[] { 1, -1 })
            {
                var filtered = new GOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue, determinantSign: component);
                var selected = actual.Where(c => c.Class.DeterminantSign == component).ToArray();
                Assert.Equal(selected.Select(c => c.Id), filtered.ClassTypes.Select(c => c.Id));
                Assert.Equal(catalog.GroupOrder.DivideExact(2 * (LaurentPolynomial.Variable - 1)),
                    selected.Aggregate(LaurentPolynomial.Zero, (sum, c) => sum + c.Class.ClassMultiplicity * c.Class.ClassSize));
                var total = sample.Totals.Single(t => t.Branch == Branch(branch) && t.Component == component);
                foreach (var (q, count) in sample.Fields.Zip(total.Counts))
                {
                    var field = BigInteger.Parse(q); var n = BigInteger.Parse(count);
                    Assert.Equal(n, filtered.ClassCount(field));
                    Assert.Equal(n * (field - 1) / 2, filtered.MultiplierBranchClassCount(field));
                    Assert.Equal(selected.Where(c => c.Class.Multiplicity(field) > 0).Select(c => c.Id),
                        filtered.Specialize(field).Select(c => c.Family.Id));
                }
            }
            var semi = new GOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue, semisimpleOnly: true);
            Assert.Equal(actual.Where(c => c.Class.IsSemisimple).Select(c => c.Id), semi.ClassTypes.Select(c => c.Id));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ValidatesNativeRootsOrbitsAndDecoratedScalarLifts(int index)
    {
        var sample = Oracle.Catalogs[index];
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
        {
            var catalog = new GOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue);
            var reopened = new GOClassCatalog(2 * sample.Rank, sample.Witt, branch, sample.Residue);
            foreach (var e in sample.Entries.Where(e => e.Branch == Branch(branch)))
                foreach (var point in e.Points)
                {
                    var c = catalog.Class(e.Id).Class;
                    var q = BigInteger.Parse(point.FieldSize);
                    var values = point.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                    c.ValidateRepresentative(q, values);
                    reopened.Class(e.Id).Class.ValidateRepresentative(q, values);
                    Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(q, new Dictionary<string, Rational>(values) { ["c"] = values["c"] + new Rational(1, 3) }));
                    Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(q, new Dictionary<string, Rational>(values) { ["extra"] = 0 }));
                    var missing = new Dictionary<string, Rational>(values); missing.Remove("mu");
                    Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(q, missing));
                }
        }
    }

    private static string Branch(MultiplierSquareClass branch) => branch == MultiplierSquareClass.Square ? "square" : "nonsquare";

    private static void Same(Mark expected, GOClassMark actual)
    {
        switch (expected.Kind)
        {
            case "square":
                var square = Assert.IsType<GOClassMark.Square>(actual);
                Even(expected.PlusOne, square.Positive); Even(expected.MinusOne, square.Negative);
                Assert.Equal(expected.Orientations, square.Orientations.Select(o => o.ToString().ToLowerInvariant()));
                break;
            case "square-outer":
                var outer = Assert.IsType<GOClassMark.SquareOuter>(actual);
                Odd(expected.PlusOne!, outer.Positive); Odd(expected.MinusOne!, outer.Negative);
                Assert.Equal(expected.MinusDiscriminant, outer.NegativeDiscriminantSign);
                Assert.Equal(expected.PositiveDiscriminant, outer.PositiveDiscriminantSign);
                break;
            case "nonsquare":
                var nonsquare = Assert.IsType<GOClassMark.Nonsquare>(actual);
                Even(expected.Exchanged, nonsquare.Exchanged);
                Assert.Equal(expected.Orientations, nonsquare.Orientations.Select(o => o.ToString().ToLowerInvariant()));
                break;
            default:
                var other = Assert.IsType<GOClassMark.NonsquareOuter>(actual);
                Odd(expected.Exchanged!, other.Exchanged);
                break;
        }
    }

    private static void Even(Block? expected, SOEvenBlock? actual)
    {
        if (expected == null) { Assert.Null(actual); return; }
        Assert.NotNull(actual);
        Assert.Equal(expected.Rank, actual.Rank); Assert.Equal(expected.Form == "split" ? 1 : -1, actual.WittSign);
        Assert.Equal(expected.Partition, actual.Partition); Assert.Equal(expected.Labels, actual.Labels);
    }
    private static void Odd(Block expected, SOOddBlock actual)
    {
        Assert.Equal(expected.Rank, actual.Rank);
        Assert.Equal(expected.Partition, actual.Partition); Assert.Equal(expected.Labels, actual.Labels);
    }
}
