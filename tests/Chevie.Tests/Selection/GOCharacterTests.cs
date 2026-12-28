using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GOCharacterTests
{
    private sealed record Slot(int Degree, int Sign, int[] Partition, int? MultiplierPower);
    private sealed record Core(int Rank, string Form, int CharacterIndex, bool Degenerate);
    private sealed record Input(string Name, string[] Modulus);
    private sealed record Coordinate(string Name, int Degree, int Sign, string[] Modulus, int? MultiplierPower);
    private sealed record Condition(string Kind, int Coordinate, int Degree, int Sign, int Left, int Right);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Point(string FieldSize, string[] Exponents);
    private sealed record Data(string[] Restriction, Slot[] Slots, Core? Positive, Core? Negative,
        int[][] PositiveSymbol, int[][] NegativeSymbol, bool Spinor, string? Orientation, string? Constituent,
        string ConnectedExtension, string GraphAction, string[] Degree, string[] Multiplicity,
        Input[] Inputs, Coordinate[] Coordinates, Condition[] Conditions, Capacity[] Capacities, string[] Counts, Point[] Points);
    private sealed record Column(int Index, string Id, string Label, string[] Multiplicity, string[] Counts);
    private sealed record Row(string Id, string Label, string Extension, int Data);
    private sealed record Catalog(int Rank, int Witt, int Residue, string[] Fields, Row[] Entries, int ClassCount,
        Column[] Columns, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Data[] Rows);
    private static readonly Fixture Oracle = Read<Fixture>("go-characters.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesNativeOrderCliffordRestrictionsExactDegreesAndFamilyCounts(int index)
    {
        Assert.Equal("63ea83a9ef4ee32df34d10d5e8aa252e7d74962f", Oracle.Revision);
        var s = Oracle.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.GOEven(s.Rank, s.Witt, s.Residue);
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
            Assert.Equal(e.Restriction, r.Restriction.Select(g => g.Id));
            Assert.Same(r.Connected, r.Restriction[0]);
            Assert.Equal(r.Restriction.SelectMany(g => g.Restriction), r.OrthogonalRestriction);
            Check(e.Positive, r.Orthogonal.Positive); Check(e.Negative, r.Orthogonal.Negative);
            Assert.Equal(e.PositiveSymbol[0], r.Orthogonal.PositiveSymbol.Upper);
            Assert.Equal(e.PositiveSymbol[1], r.Orthogonal.PositiveSymbol.Lower);
            Assert.Equal(e.NegativeSymbol[0], r.Orthogonal.NegativeSymbol.Upper);
            Assert.Equal(e.NegativeSymbol[1], r.Orthogonal.NegativeSymbol.Lower);
            Assert.Equal(e.Spinor, r.Orthogonal.SpinorTwist);
            Assert.Equal(e.Orientation, r.Orthogonal.Orientation?.ToString().ToLowerInvariant());
            Assert.Equal<int?>(e.Constituent switch { "+" => 0, "-" => 1, _ => null }, r.Orthogonal.Constituent);
            Assert.Equal(e.GraphAction, r.GraphAction.ToString().ToLowerInvariant());
            Assert.Equal(entry.Extension switch { "1" => GOExtension.Positive, "-1" => GOExtension.Negative, _ => GOExtension.Induced }, r.Extension);
            Assert.Equal(e.ConnectedExtension switch { "1" => GSOExtension.Marked, "-1" => GSOExtension.QuadraticTwist, _ => GSOExtension.Induced },
                r.Connected.Extension);
            Assert.Equal(entry.Extension == "induced" ? 2 : 1, r.DeterminantTwistStabilizer);
            Assert.Equal(entry.Extension == "induced" ? 2 : 1, r.GraphOrbitSize);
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
            Assert.Equal(r.Restriction.Aggregate(LaurentPolynomial.Zero, (sum, g) => sum + g.Degree), r.Degree);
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
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
            foreach (var component in new[] { 1, -1 })
            {
                var classes = catalog.ClassCatalog(branch, component);
                foreach (var c in classes.ClassTypes)
                    Assert.Equal(c.Id, catalog.Class(c.Id).Id);
            }

        static void Check(Core? expected, SOEvenFixedCharacter? actual)
        {
            if (expected == null) { Assert.Null(actual); return; }
            Assert.NotNull(actual);
            Assert.Equal((expected.Rank, expected.Form == "split" ? 1 : -1, expected.CharacterIndex, expected.Degenerate),
                (actual.Rank, actual.WittSign, actual.CharacterIndex, actual.IsDegenerate));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ValidatesUnreducedMarkedCharactersAndReplaysImmutableFamilyScope(int index)
    {
        var s = Oracle.Catalogs[index];
        var catalog = new GOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        var reopened = new GOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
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
                Assert.Equal(Polynomial(Oracle.Rows[entry.Data].Degree).Evaluate(q).Numerator, point.Degree);
                digits[^1] += 19;
                Assert.Equal(p.Exponents.Select(BigInteger.Parse), point.Exponents);
                var copy = reopened.Representative(point);
                Assert.Equal(point.Exponents, copy.Exponents);
                Assert.Equal(point.Degree, copy.Degree);
            }
    }
}
