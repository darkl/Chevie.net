using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GSOCharacterTests
{
    private sealed record Slot(int Degree, int Sign, int[] Partition, int? MultiplierPower);
    private sealed record Core(int Rank, string Form, int CharacterIndex, bool Degenerate);
    private sealed record Input(string Name, string[] Modulus);
    private sealed record Coordinate(string Name, int Degree, int Sign, string[] Modulus, int? MultiplierPower);
    private sealed record Condition(string Kind, int Coordinate, int Degree, int Sign, int Left, int Right);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Point(string FieldSize, string[] Exponents, string Degree);
    private sealed record Data(Slot[] Slots, Core? Positive, Core? Negative,
        int[][] PositiveSymbol, int[][] NegativeSymbol, bool Spinor, string? Orientation, string? Constituent,
        string GraphAction, string[] Degree, string[] OrthogonalDegree, string[] Multiplicity,
        Input[] Inputs, Coordinate[] Coordinates, Condition[] Conditions, Capacity[] Capacities, string[] Counts, Point[] Points);
    private sealed record Column(int Index, string Id, string Label, string[] Multiplicity, string[] Counts);
    private sealed record Row(string Id, string Label, string Extension, int Data);
    private sealed record Catalog(int Rank, int Witt, int Residue, string[] Fields, Row[] Entries, int ClassCount, Column[] Columns, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Data[] Rows);
    private static readonly Fixture Oracle = Read<Fixture>("gso-characters.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactNativeLabelsCliffordBranchesDegreesAndCountsMatchTypeScript(int index)
    {
        Assert.Equal("481a276ce56b57e3a4de186a38fd93a02d811649", Oracle.Revision);
        var s = Oracle.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.GSOEven(s.Rank, s.Witt, s.Residue);
        var page = catalog.Characters(limit: s.Entries.Length);
        Assert.Null(page.NextOffset);
        Assert.Equal(s.Entries.Length, page.Items.Count);
        Assert.Equal(page.Items.Count, page.Items.Select(r => r.Id).Distinct().Count());
        var mass = LaurentPolynomial.Zero;
        foreach (var (entry, r) in s.Entries.Zip(page.Items))
        {
            var e = Oracle.Rows[entry.Data];
            Assert.Equal((entry.Id, entry.Label), (r.Id, r.Label));
            Assert.Same(r, catalog.Character(entry.Id));
            Check(e.Positive, r.Orthogonal.Positive); Check(e.Negative, r.Orthogonal.Negative);
            Assert.Equal(e.PositiveSymbol[0], r.Orthogonal.PositiveSymbol.Upper);
            Assert.Equal(e.PositiveSymbol[1], r.Orthogonal.PositiveSymbol.Lower);
            Assert.Equal(e.NegativeSymbol[0], r.Orthogonal.NegativeSymbol.Upper);
            Assert.Equal(e.NegativeSymbol[1], r.Orthogonal.NegativeSymbol.Lower);
            Assert.Equal(e.Spinor, r.Orthogonal.SpinorTwist);
            Assert.Equal(e.Orientation, r.Orthogonal.Orientation?.ToString().ToLowerInvariant());
            Assert.Equal<int?>(e.Constituent switch { "+" => 0, "-" => 1, _ => null }, r.Orthogonal.Constituent);
            Assert.Equal(e.GraphAction, r.GraphAction.ToString().ToLowerInvariant());
            Assert.Equal(entry.Extension switch { "1" => GSOExtension.Marked, "-1" => GSOExtension.QuadraticTwist, _ => GSOExtension.Induced }, r.Extension);
            Assert.Equal(entry.Extension == "induced" ? 2 : 1, r.TwistStabilizer);
            Assert.Equal(entry.Extension == "induced" ? 2 : 1, r.Restriction.Count);
            Assert.All(r.Restriction, so => Assert.Equal(Polynomial(e.OrthogonalDegree), so.Degree));
            if (r.Restriction.Count == 2) Assert.Equal(new int?[] { 0, 1 }, r.Restriction.Select(so => so.Constituent));
            Assert.Equal(e.Slots.Select(x => (x.Degree, x.Sign, string.Join(",", x.Partition))),
                r.Orbits.Select(x => (x.Degree, x.Sign, string.Join(",", x.Partition))));
            Assert.Equal(e.Slots.Select(x => x.MultiplierPower), r.MultiplierPowers);
            Assert.Equal(e.Inputs.Select(x => (x.Name, Polynomial(x.Modulus))), r.Inputs);
            Assert.Equal(e.Coordinates.Select(x => (x.Name, x.Degree, x.Sign, Polynomial(x.Modulus), x.MultiplierPower)),
                r.Coordinates.Select(x => (x.Name, x.Degree, x.Sign, x.Modulus, x.MultiplierPower)));
            Assert.Equal(e.Conditions.Where(c => c.Kind == "distinct-dual-orbits").Select(c => (c.Left, c.Right)), r.DistinctOrbitPairs);
            foreach (var condition in e.Conditions.Where(c => c.Kind == "full-reciprocal-orbit"))
                Assert.Equal((condition.Degree, condition.Sign), (r.Orbits[condition.Coordinate].Degree, r.Orbits[condition.Coordinate].Sign));
            Assert.Equal(e.Capacities.Select(c => (c.Degree, c.Sign, c.Required, Polynomial(c.Available))), r.Capacities);
            Assert.Equal(Polynomial(e.Degree), r.Degree);
            Assert.Equal(Polynomial(e.Multiplicity), r.Multiplicity);
            foreach (var (q, count) in s.Fields.Zip(e.Counts))
                Assert.Equal(BigInteger.Parse(count), catalog.Multiplicity(entry.Id, BigInteger.Parse(q)));
            mass += r.Multiplicity * r.Degree.Pow(2);
        }
        Assert.Equal(catalog.GroupOrder, mass);
        Assert.Equal(s.ClassCount, catalog.Classes(limit: s.ClassCount).Items.Count);
        foreach (var e in s.Columns)
        {
            var c = catalog.Classes(e.Index, 1).Items.Single();
            Assert.Equal((e.Id, e.Label), (c.Id, c.Label));
            Assert.Same(c, catalog.Class(e.Id));
            Assert.Equal(Polynomial(e.Multiplicity), c.Multiplicity);
            foreach (var (q, count) in s.Fields.Zip(e.Counts))
                Assert.Equal(BigInteger.Parse(count), catalog.Multiplicity(e.Id, BigInteger.Parse(q)));
        }
        foreach (var total in s.Totals)
        {
            var q = BigInteger.Parse(total[0]);
            Assert.True(catalog.Admits(q));
            Assert.Equal(BigInteger.Parse(total[1]), catalog.CharacterCount(q));
            Assert.Equal(BigInteger.Parse(total[2]), catalog.ClassCount(q));
            Assert.Equal(catalog.ClassCount(q), catalog.CharacterCount(q));
        }
        Assert.Equal(page.Items.Take(2).Select(r => r.Id), catalog.Characters(limit: 2).Items.Select(r => r.Id));
        Assert.Null(catalog.Characters(s.Entries.Length - 1, 1).NextOffset);
        Assert.Equal(catalog.ClassCatalog().Dimension, catalog.Dimension);

        static void Check(Core? expected, SOEvenFixedCharacter? actual)
        {
            if (expected is null) { Assert.Null(actual); return; }
            Assert.NotNull(actual);
            Assert.Equal((expected.Rank, expected.Form == "split" ? 1 : -1, expected.CharacterIndex, expected.Degenerate),
                (actual.Rank, actual.WittSign, actual.CharacterIndex, actual.IsDegenerate));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void MarkedCharactersRetainUnreducedCoordinatesAndReplayScope(int index)
    {
        var s = Oracle.Catalogs[index];
        var catalog = new GSOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        var reopened = new GSOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        foreach (var entry in s.Entries)
            foreach (var p in Oracle.Rows[entry.Data].Points)
            {
                var q = BigInteger.Parse(p.FieldSize);
                var digits = p.Exponents.Select(BigInteger.Parse).ToArray();
                catalog.ValidateParameters(entry.Id, q, digits);
                var point = catalog.Representative(entry.Id, q, digits);
                Assert.Equal(digits, point.Exponents);
                Assert.Equal(q, point.FieldSize);
                Assert.Equal(entry.Id, point.Character.Id);
                Assert.Equal(BigInteger.Parse(p.Degree), point.Degree);
                digits[^1] += 7;
                Assert.Equal(p.Exponents.Select(BigInteger.Parse), point.Exponents);
                var replay = reopened.Representative(point);
                Assert.Equal(point.Exponents, replay.Exponents);
                Assert.Equal(point.Degree, replay.Degree);
                var bad = point.Exponents.ToArray();
                if (bad.Length > 1)
                {
                    bad[0] = 0;
                    Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(entry.Id, q, bad));
                }
                Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(entry.Id, q, point.Exponents.SkipLast(1).ToArray()));
            }
    }
}
