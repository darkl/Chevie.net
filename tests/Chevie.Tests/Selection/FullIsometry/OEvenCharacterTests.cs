using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class OEvenCharacterTests
{
    private sealed record Core(int Rank, string Form, int CharacterIndex, bool Degenerate);
    private sealed record Input(string Name, string[] Modulus);
    private sealed record Condition(string Kind, int Coordinate, int Degree, int Sign, int Left, int Right);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Point(string Size, string[] Digits, bool Valid);
    private sealed record Pool(SpTorusFixture.Factor[] Slots, Input[] Inputs, string[] Counts, Point[] Points,
        Condition[] Conditions, string[] Multiplicity, Capacity[] Capacities);
    private sealed record Data(Core? Positive, Core? Negative, bool Spinor, int[][] PositiveSymbol,
        int[][] NegativeSymbol, string? Orientation, string? Constituent, string[] Degree);
    private sealed record Entry(string Suffix, string Label, string Extension, string[] Restriction, int Pool, int Data);
    private sealed record Column(int Index, string Id, string Label, string[] Counts);
    private sealed record Catalog(int Rank, int Witt, int Residue, string Prefix, string SoPrefix, string[] Fields,
        Entry[] Entries, Column[] Columns, string[] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Data[] Data, Pool[] Pools);
    private static readonly Fixture Oracle = Read<Fixture>("o-even-characters.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedGraphRestrictionsRetainNativeIdsAndExactCoefficients(int index)
    {
        Assert.Equal("892791ded7757462ca32fa365c5282be3c69c1a5", Oracle.Revision);
        var s = Oracle.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.OEven(s.Rank, s.Witt, s.Residue);
        var page = catalog.Characters(limit: s.Entries.Length);
        Assert.Null(page.NextOffset);
        Assert.Equal(s.Entries.Length, page.Items.Count);
        Assert.Equal(page.Items.Count, page.Items.Select(r => r.Id).Distinct().Count());
        var fields = s.Fields.Select(BigInteger.Parse).ToArray();
        var order = LaurentPolynomial.Zero;
        foreach (var (e, row) in s.Entries.Zip(page.Items))
        {
            var d = Oracle.Data[e.Data];
            var pool = Oracle.Pools[e.Pool];
            Assert.Equal((s.Prefix + e.Suffix, e.Label), (row.Id, row.Label));
            Assert.Same(row, catalog.Character(row.Id));
            Assert.Equal(e.Restriction.Select(id => s.SoPrefix + id), row.Restriction.Select(r => r.Id));
            Assert.Same(row.Restriction[0], row.Orthogonal);
            Assert.Equal(e.Extension switch
            {
                "1" => OEvenExtension.Positive, "-1" => OEvenExtension.Negative,
                "induced" => OEvenExtension.Induced, _ => throw new InvalidDataException()
            }, row.Extension);
            var induced = e.Extension == "induced";
            Assert.Equal(induced ? OrthogonalGraphAction.Orientation : OrthogonalGraphAction.Invariant, row.GraphAction);
            Assert.Equal(induced ? 2 : 1, row.GraphOrbitSize);
            Assert.Equal(row.GraphOrbitSize, row.DeterminantTwistStabilizer);
            var so = row.Orthogonal;
            Check(d.Positive, so.Positive);
            Check(d.Negative, so.Negative);
            Assert.Equal(d.PositiveSymbol[0], so.PositiveSymbol.Upper);
            Assert.Equal(d.PositiveSymbol[1], so.PositiveSymbol.Lower);
            Assert.Equal(d.NegativeSymbol[0], so.NegativeSymbol.Upper);
            Assert.Equal(d.NegativeSymbol[1], so.NegativeSymbol.Lower);
            Assert.Equal(d.Spinor, so.SpinorTwist);
            Assert.Equal(d.Orientation, so.Orientation?.ToString().ToLowerInvariant());
            Assert.Equal<int?>(d.Constituent switch { "+" => 0, "-" => 1, _ => null }, so.Constituent);
            Assert.Equal(Polynomial(d.Degree), row.Degree);
            Assert.Equal(row.Degree, row.Restriction.Aggregate(LaurentPolynomial.Zero, (sum, r) => sum + r.Degree));
            Assert.Equal(Polynomial(pool.Multiplicity), row.Multiplicity);
            Assert.Equal(pool.Capacities.Select(c => (c.Degree, c.Sign, c.Required, Polynomial(c.Available))), row.Capacities);
            Assert.Equal(pool.Inputs.Select(i => (i.Name, Polynomial(i.Modulus))), row.Inputs);
            Assert.Equal(pool.Slots.Length, row.Orbits.Count);
            foreach (var (slot, orbit) in pool.Slots.Zip(row.Orbits)) Assert.Equal(slot.Partition, orbit.Partition);
            Assert.Equal(pool.Conditions.Where(c => c.Kind == "full-reciprocal-orbit")
                .Select(c => (c.Coordinate, c.Degree, c.Sign)), row.Orbits.Select((o, i) => (i, o.Degree, o.Sign)));
            Assert.Equal(pool.Conditions.Where(c => c.Kind == "distinct-dual-orbits").Select(c => (c.Left, c.Right)),
                row.DistinctOrbitPairs);
            foreach (var (q, count) in fields.Zip(pool.Counts))
                Assert.Equal(BigInteger.Parse(count), catalog.Multiplicity(row.Id, q));
            order += row.Multiplicity * row.Degree.Pow(2);
        }
        Assert.Equal(catalog.GroupOrder, order);
        Assert.Equal(catalog.ClassCatalog().ClassCountFormula, catalog.CharacterCountFormula);
        foreach (var (q, count) in fields.Zip(s.Totals))
        {
            Assert.Equal(BigInteger.Parse(count), catalog.CharacterCount(q));
            Assert.Equal(catalog.ClassCount(q), catalog.CharacterCount(q));
        }
        foreach (var column in s.Columns)
        {
            var entry = Assert.Single(catalog.Classes(column.Index, 1).Items);
            Assert.Equal((column.Id, column.Label), (entry.Id, entry.Label));
            Assert.Same(entry, catalog.Class(column.Id));
            foreach (var (q, count) in fields.Zip(column.Counts))
                Assert.Equal(BigInteger.Parse(count), catalog.Multiplicity(column.Id, q));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExponentGuardsAndImmutableReplayMatchTheNativeOrbitConditions(int index)
    {
        var s = Oracle.Catalogs[index];
        var catalog = new OEvenCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        var reopened = OrdinaryCharacterSelector.OEven(s.Rank, s.Witt, s.Residue);
        foreach (var e in s.Entries.DistinctBy(e => (e.Pool, e.Extension)))
        foreach (var p in Oracle.Pools[e.Pool].Points)
        {
            var id = s.Prefix + e.Suffix;
            var q = BigInteger.Parse(p.Size);
            var exponents = p.Digits.Select(BigInteger.Parse).ToArray();
            if (!p.Valid)
            {
                Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(id, q, exponents));
                continue;
            }
            var point = catalog.Representative(id, q, exponents);
            Array.Clear(exponents);
            var copy = reopened.Representative(point);
            Assert.Equal(id, copy.Character.Id);
            Assert.Equal(p.Digits.Select(BigInteger.Parse), copy.Exponents);
            Assert.Equal(Polynomial(Oracle.Data[e.Data].Degree).Evaluate(q), new Rational(copy.Degree));
        }
    }

    private static void Check(Core? expected, SOEvenFixedCharacter? actual)
    {
        if (expected == null) { Assert.Null(actual); return; }
        Assert.NotNull(actual);
        Assert.Equal((expected.Rank, expected.Form == "split" ? 1 : -1, expected.CharacterIndex, expected.Degenerate),
            (actual.Rank, actual.WittSign, actual.CharacterIndex, actual.IsDegenerate));
    }
}
