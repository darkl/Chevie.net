using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GOOddTests
{
    private sealed record Input(string Name, long? FieldDegree, string[]? Modulus);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Entry(string Id, string Label, JsonElement[] Marks, Input[] Inputs, Capacity[] Capacities,
        string[] Multiplicity, string[] Counts, string[]? Degree, string[]? Centralizer);
    private sealed record Power(string Orbit, string[] Exponent);
    private sealed record Term(string[] Coefficient, SpTorusFixture.Power[][] Arguments, Power[] Powers);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues, Exact Value);
    private sealed record Pair(string CharacterId, string ClassId, int Expression);
    private sealed record Expression(string[] Degree, Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(string Group, int Residue, int Rank, string[] Fields, Entry[] Rows, Entry[] Columns, Pair[] Pairs, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Expression[] Expressions);
    private static readonly Fixture Data = Read<Fixture>("go-odd.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));
    internal static GOOddCharacterSelector Open(bool special, int rank, int residue) =>
        special ? OrdinaryCharacterSelector.GSOOdd(rank, residue) : OrdinaryCharacterSelector.GOOdd(rank, residue);

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeCatalogsAndExactScalarMultiplicitiesMatchTypeScript(int index)
    {
        Assert.Equal("7664409cfb17da9f66d215f86ddab6884a4c3a76", Data.Revision);
        var test = Data.Catalogs[index]; var s = Open(test.Group == "GSO", test.Rank, test.Residue);
        var rows = s.Characters(limit: 10000); var columns = s.Classes(limit: 10000);
        Assert.Null(rows.NextOffset); Assert.Null(columns.NextOffset);
        Assert.Equal(test.Rows.Length, rows.Items.Count); Assert.Equal(test.Columns.Length, columns.Items.Count);
        foreach (var (a, b) in test.Rows.Zip(rows.Items))
        {
            Assert.Equal((a.Id, a.Label), (b.Id, b.Label)); Assert.Same(b, s.Character(a.Id));
            Assert.Equal(Polynomial(a.Degree!), b.Degree); Assert.Equal(Polynomial(a.Multiplicity), b.Multiplicity);
            Assert.Equal(a.Inputs.Select(i => (i.Name, Polynomial(i.Modulus!))), b.Inputs);
            var positive = a.Marks[0].GetProperty("positive").Deserialize<int[][]>()!;
            var negative = a.Marks[0].GetProperty("negative").Deserialize<int[][]>()!;
            Assert.Equal(positive[0], b.PositiveSymbol.Upper); Assert.Equal(positive[1], b.PositiveSymbol.Lower);
            if (negative.Length == 0) Assert.Null(b.NegativeSymbol);
            else { Assert.Equal(negative[0], b.NegativeSymbol!.Upper); Assert.Equal(negative[1], b.NegativeSymbol.Lower); }
            Counts(a, b.Id, b.Capacities);
        }
        foreach (var (a, b) in test.Columns.Zip(columns.Items))
        {
            Assert.Equal((a.Id, a.Label), (b.Id, b.Label)); Assert.Same(b, s.Class(a.Id));
            Assert.Equal(Polynomial(a.Multiplicity), b.Multiplicity);
            Assert.Equal(Polynomial(a.Centralizer!), b.CentralizerOrder);
            Assert.Equal(s.GroupOrder, b.ClassSize * b.CentralizerOrder);
            Assert.Equal(a.Inputs.Select(i => (i.Name, i.FieldDegree!.Value)), b.Inputs);
            Assert.Equal(a.Marks.Length, b.Blocks.Count);
            foreach (var (m, block) in a.Marks.Zip(b.Blocks))
            {
                Assert.Equal((m.GetProperty("sign").GetInt32(), m.GetProperty("rank").GetInt32(), m.GetProperty("label").GetString()),
                    (block.Sign, block.Rank, block.Label));
                if (m.TryGetProperty("discriminantSign", out var d)) Assert.Equal(d.GetInt32(), block.DiscriminantSign);
                if (m.TryGetProperty("form", out var form)) Assert.Equal(form.GetString() == "split" ? 1 : -1, block.WittSign);
            }
            Counts(a, b.Id, b.Capacities);
        }
        foreach (var t in test.Totals)
        {
            var q = BigInteger.Parse(t[0]);
            Assert.Equal(BigInteger.Parse(t[1]), s.CharacterCount(q)); Assert.Equal(BigInteger.Parse(t[2]), s.ClassCount(q));
            Assert.Equal(s.ClassCount(q), s.CharacterCount(q));
        }
        void Counts(Entry expected, string id, IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> actual)
        {
            Assert.Equal(expected.Capacities.Length, actual.Count);
            foreach (var (a, b) in expected.Capacities.Zip(actual))
            {
                Assert.Equal((a.Degree, a.Sign, a.Required), (b.Degree, b.Sign, b.Required)); Assert.Equal(Polynomial(a.Available), b.Available);
            }
            foreach (var (q, n) in test.Fields.Zip(expected.Counts)) Assert.Equal(BigInteger.Parse(n), s.Multiplicity(id, BigInteger.Parse(q)));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactCoefficientsPowersPagesAndMarkedValuesRetainTheNativeScalarChart(int index)
    {
        var test = Data.Catalogs[index]; var special = test.Group == "GSO";
        var s = Open(special, test.Rank, test.Residue); var reopened = Open(special, test.Rank, test.Residue);
        foreach (var pair in test.Pairs)
        {
            var expected = Data.Expressions[pair.Expression];
            var full = s.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal(Polynomial(expected.Degree), full.Degree); Assert.Same(full, s.Expression(pair.CharacterId, pair.ClassId));
            Check(expected.Terms, full.Terms);
            Check(expected.Terms, s.Expression(pair.CharacterId, full.Class.Class).Terms);
            foreach (var p in expected.Pages)
            {
                var page = s.ExpressionPage(pair.CharacterId, pair.ClassId, p.Offset, p.Limit);
                Assert.Equal((pair.CharacterId, pair.ClassId), (page.Character.Id, page.Class.Id));
                Assert.Equal(p.NextOffset, page.Terms.NextOffset); Check(p.Items, page.Terms.Items);
            }
            foreach (var p in expected.Points)
            {
                var q = BigInteger.Parse(p.FieldSize); var marks = p.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                var digits = p.Character.Select(BigInteger.Parse).ToArray();
                var point = s.Representative(pair.CharacterId, pair.ClassId, q, marks, digits);
                var value = s.Specialize(point);
                Assert.Equal(full.Degree.Evaluate(q), new Rational(value.Degree));
                Assert.Equal(p.Value.Number(), value.Value);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
                Assert.Equal(value.Value, reopened.Specialize(point).Value);
            }
        }
    }
    private static void Check(Term[] expected, IReadOnlyList<SOOddCharacterTerm> actual)
    {
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (a, b) in expected.Zip(actual))
        {
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient); Assert.False(b.QuadraticMinusOne);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) Assert.Equal(x.Select(p => p.Value()), y);
            Assert.Equal(a.Powers.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))), b.QuadraticPowers);
        }
    }
}
