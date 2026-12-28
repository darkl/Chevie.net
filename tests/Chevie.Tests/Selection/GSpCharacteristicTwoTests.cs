using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GSpCharacteristicTwoTests
{
    private sealed record Input(string Name, long? FieldDegree, string[]? Modulus);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Entry(string Id, string Label, JsonElement Domain, JsonElement[] Marks, Input[] Inputs,
        string[] Multiplicity, Capacity[] Capacities, string[] Counts, string[]? Degree, string[]? Centralizer,
        string[]? FixedMultiplicity, string? Name);
    private sealed record Term(string[] Coefficient, JsonElement[] Arguments);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, Dictionary<string, string> Eigenvalues, string[] Character, Exact Value);
    private sealed record Pair(string CharacterId, string ClassId, string[] Degree, Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, string[] Fields, Entry[] Rows, Entry[] Columns, Pair[] Pairs, string[][] Totals);
    private sealed record Custom(string? Multiplier, string Name, string[] Multiplicity, string[] Eigenvalues);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Custom[] Custom);
    private static readonly Fixture Data = Read<Fixture>("gsp-characteristic-two.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedCatalogsCountsAndMultiplierDomainsMatchPinnedTypeScript(int index)
    {
        Assert.Equal("6d3df4df1cd40eef374df9e6bed78001a53e66ed", Data.Revision);
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(test.Rank);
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
            Assert.Equal(Polynomial(expected.Multiplicity), row.Multiplicity);
            Assert.Equal(Polynomial(expected.Degree!), row.Degree);
            Assert.Equal(expected.Inputs.Select(i => (i.Name, Polynomial(i.Modulus!))), row.Inputs);
            Assert.Equal(expected.Domain.GetProperty("weights").Deserialize<int[]>(), row.ScalarWeights);
            Assert.Equal(expected.Domain.GetProperty("twistStabilizer").GetInt32(), row.TwistStabilizer);
            var positive = expected.Marks[0].GetProperty("positive").Deserialize<int[][]>()!;
            Assert.Equal(positive[0], row.PositiveSymbol.Upper); Assert.Equal(positive[1], row.PositiveSymbol.Lower);
            CheckCounts(expected, row.Id, row.Capacities);
        }
        foreach (var (expected, column) in test.Columns.Zip(columns.Items))
        {
            Assert.Equal((expected.Id, expected.Label), (column.Id, column.Label));
            Assert.Same(column, selector.Class(column.Id));
            Assert.Equal(Polynomial(expected.Multiplicity), column.Multiplicity);
            Assert.Equal(Polynomial(expected.FixedMultiplicity!), column.Class.ClassMultiplicity);
            Assert.Equal(expected.Name, column.Class.TypeName);
            Assert.Equal(Polynomial(expected.Centralizer!), column.CentralizerOrder);
            Assert.Equal(selector.GroupOrder, column.ClassSize * column.CentralizerOrder);
            Assert.Equal(expected.Inputs.Select(i => (i.Name, i.FieldDegree!.Value)), column.Inputs);
            var roots = expected.Domain.GetProperty("selfDual").EnumerateArray().ToArray();
            if (roots.Length == 0) Assert.Null(column.Class.SelfDual);
            else Assert.Equal(roots[0].GetProperty("unipotentLabel").GetString(), column.Class.SelfDual!.UnipotentLabel);
            Assert.Single(column.Representatives);
            Assert.Equal(roots.Select(r => r.GetProperty("unipotentLabel").GetString()), column.Representatives[0]);
            CheckCounts(expected, column.Id, column.Capacities);
        }
        foreach (var totals in test.Totals)
        {
            var q = BigInteger.Parse(totals[0]);
            Assert.Equal(BigInteger.Parse(totals[1]), selector.CharacterCount(q));
            Assert.Equal(BigInteger.Parse(totals[2]), selector.ClassCount(q));
            Assert.Equal(selector.ClassCount(q), (q - 1) * selector.ClassCatalog.ClassCount(q));
        }
        Assert.Equal(test.Rows.Take(3).Select(r => r.Id), selector.Characters(0, 3).Items.Select(r => r.Id));

        void CheckCounts(Entry expected, string id, IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> capacities)
        {
            Assert.Equal(expected.Capacities.Length, capacities.Count);
            foreach (var (a, b) in expected.Capacities.Zip(capacities))
            {
                Assert.Equal((a.Degree, a.Sign, a.Required), (b.Degree, b.Sign, b.Required));
                Assert.Equal(Polynomial(a.Available), b.Available);
            }
            foreach (var (q, count) in test.Fields.Zip(expected.Counts))
                Assert.Equal(BigInteger.Parse(count), selector.Multiplicity(id, BigInteger.Parse(q)));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void SelectedAndSuppliedValuesRetainExactOrderedPhasesAndReplay(int index)
    {
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(test.Rank);
        var reopened = OrdinaryCharacterSelector.GSpCharacteristicTwo(test.Rank);
        foreach (var pair in test.Pairs)
        {
            var full = selector.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal(Polynomial(pair.Degree), full.Degree);
            Assert.Same(full, selector.Expression(pair.CharacterId, pair.ClassId));
            Check(pair.Terms, full.Terms);
            var supplied = selector.Expression(pair.CharacterId, full.Class.Class);
            Check(pair.Terms, supplied.Terms);
            foreach (var window in pair.Pages)
            {
                var page = selector.ExpressionPage(pair.CharacterId, pair.ClassId, window.Offset, window.Limit);
                Assert.Equal((pair.CharacterId, pair.ClassId), (page.Character.Id, page.Class.Id));
                Assert.Equal(window.NextOffset, page.Terms.NextOffset);
                Check(window.Items, page.Terms.Items);
            }
            foreach (var point in pair.Points)
            {
                var q = BigInteger.Parse(point.FieldSize);
                var values = point.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                var digits = point.Character.Select(BigInteger.Parse).ToArray();
                var marked = selector.Representative(pair.CharacterId, pair.ClassId, q, values, digits);
                var actual = selector.Specialize(marked);
                Assert.Equal(full.Degree.Evaluate(q), new Rational(actual.Degree));
                Assert.Equal(point.Value.Number(), actual.Value);
                Assert.Equal(actual.Value, actual.Terms.Aggregate(Cyclotomic.Zero, (s, t) => s + t.Contribution));
                Assert.Equal(actual.Value, supplied.Specialize(q, values, digits).Value);
                Assert.Equal(actual.Value, reopened.Specialize(marked).Value);
            }
        }
    }

    [Fact]
    public void SuppliedCatalogsReserveMultiplierNamesAndRetainTheirNativeProfile()
    {
        foreach (var expected in Data.Custom)
        {
            var catalog = new GSpCharacteristicTwoClassCatalog(8, expected.Multiplier is null ?
                GSpMultiplier.One : new GSpMultiplier(expected.Multiplier));
            var label = catalog.ClassInfo([new(2, -1, 1)], new(2, "4(2)"));
            Assert.Equal(expected.Name, label.TypeName);
            Assert.Equal(Polynomial(expected.Multiplicity), label.ClassMultiplicity);
            Assert.Equal(expected.Eigenvalues, label.Primary.Select(p => p.Name));
            Assert.Equal(catalog.GroupOrder, label.ClassSize * label.CentralizerOrder);
        }
    }

    private static void Check(Term[] expected, IReadOnlyList<GSpCharacterTerm> actual)
    {
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (a, b) in expected.Zip(actual))
        {
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient);
            Assert.Empty(b.Powers); Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) GSpValueTests.Argument(x, y);
        }
    }
}
