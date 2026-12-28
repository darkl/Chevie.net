using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class ProjectiveSymplecticCharacteristicTwoTests
{
    private sealed record Input(string Name, long? FieldDegree, string[]? Modulus);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Entry(string Id, string Label, JsonElement Domain, JsonElement[] Marks, Input[] Inputs,
        Capacity[] Capacities, string[] Multiplicity, string[] Counts, string[]? Degree, string[]? Centralizer, string? Name);
    private sealed record Term(string[] Coefficient, JsonElement[] Arguments);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues, Exact Value);
    private sealed record Pair(string CharacterId, string ClassId, string[] Degree, Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(string Kind, int Rank, string[] Fields, Entry[] Rows, Entry[] Columns, Pair[] Pairs, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs);
    private static readonly Fixture Data = Read<Fixture>("symplectic-characteristic-two-quotients.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));
    internal static ProjectiveSymplecticCharacteristicTwoSelector Open(bool adjoint, int rank) =>
        adjoint ? OrdinaryCharacterSelector.PGSpCharacteristicTwo(rank) : OrdinaryCharacterSelector.PSpCharacteristicTwo(rank);

    [Theory]
    [MemberData(nameof(Cases))]
    public void CatalogsRetainNativeScopeCountsSymbolsAndRationalClasses(int index)
    {
        Assert.Equal("6d3df4df1cd40eef374df9e6bed78001a53e66ed", Data.Revision);
        var test = Data.Catalogs[index]; var adjoint = test.Kind == "pgsp";
        var s = Open(adjoint, test.Rank);
        Assert.Equal(adjoint ? SymplecticQuotientKind.Adjoint : SymplecticQuotientKind.FiniteImage, s.Quotient);
        var rows = s.Characters(limit: 10000); var columns = s.Classes(limit: 10000);
        Assert.Null(rows.NextOffset); Assert.Null(columns.NextOffset);
        Assert.Equal(test.Rows.Length, rows.Items.Count); Assert.Equal(test.Columns.Length, columns.Items.Count);
        foreach (var (a, b) in test.Rows.Zip(rows.Items))
        {
            Assert.Equal((a.Id, a.Label), (b.Id, b.Label)); Assert.Same(b, s.Character(a.Id));
            Assert.Equal(Polynomial(a.Degree!), b.Degree); Assert.Equal(Polynomial(a.Multiplicity), b.Multiplicity);
            Assert.Equal(a.Inputs.Select(i => (i.Name, Polynomial(i.Modulus!))), b.Inputs);
            var symbol = a.Marks[0].GetProperty("positive").Deserialize<int[][]>()!;
            Assert.Equal(symbol[0], b.PositiveSymbol.Upper); Assert.Equal(symbol[1], b.PositiveSymbol.Lower);
            Assert.Equal(a.Domain.GetProperty("weights").Deserialize<int[]>(), b.ScalarWeights);
            Assert.Equal(adjoint ? 1 : null, b.TwistStabilizer);
            Counts(a, b.Id, b.Capacities);
        }
        foreach (var (a, b) in test.Columns.Zip(columns.Items))
        {
            Assert.Equal((a.Id, a.Label), (b.Id, b.Label)); Assert.Same(b, s.Class(a.Id));
            Assert.Equal(a.Name, b.Class.TypeName); Assert.Equal(Polynomial(a.Multiplicity), b.Multiplicity);
            Assert.Equal(Polynomial(a.Centralizer!), b.CentralizerOrder);
            Assert.Equal(s.GroupOrder, b.ClassSize * b.CentralizerOrder);
            Assert.Equal(a.Inputs.Select(i => (i.Name, i.FieldDegree!.Value)), b.Inputs);
            Assert.Equal(1, b.Class.ScalarOrder);
            var rooted = a.Domain.GetProperty("selfDual").EnumerateArray().ToArray();
            Assert.Equal(rooted.Select(b => b.GetProperty("unipotentLabel").GetString()),
                b.Class.SelfDual is { } fixedSpace ? new[] { fixedSpace.UnipotentLabel } : []);
            var supplied = s.ClassCatalog.ClassInfo(b.Class.IsometryClass.Primary.Select(p => p.Block).ToArray(), b.Class.SelfDual);
            Assert.Equal(b.Class.TypeName, supplied.TypeName);
            Counts(a, b.Id, b.Capacities);
        }
        foreach (var t in test.Totals)
        {
            var q = BigInteger.Parse(t[0]);
            Assert.Equal(BigInteger.Parse(t[1]), s.CharacterCount(q));
            Assert.Equal(BigInteger.Parse(t[2]), s.ClassCount(q));
            Assert.Equal(OrdinaryCharacterSelector.SpCharacteristicTwo(test.Rank).ClassCount(q), s.ClassCount(q));
        }
        void Counts(Entry a, string id, IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> capacities)
        {
            foreach (var (x, y) in a.Capacities.Zip(capacities))
            {
                Assert.Equal((x.Degree, x.Sign, x.Required), (y.Degree, y.Sign, y.Required));
                Assert.Equal(Polynomial(x.Available), y.Available);
            }
            foreach (var (q, n) in test.Fields.Zip(a.Counts)) Assert.Equal(BigInteger.Parse(n), s.Multiplicity(id, BigInteger.Parse(q)));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedSymbolicTermsAndExactMarkedValuesReplayAcrossScalarLifts(int index)
    {
        var test = Data.Catalogs[index]; var adjoint = test.Kind == "pgsp";
        var s = Open(adjoint, test.Rank); var reopened = Open(adjoint, test.Rank);
        foreach (var pair in test.Pairs)
        {
            var full = s.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal(Polynomial(pair.Degree), full.Degree);
            Assert.Same(full, s.Expression(pair.CharacterId, pair.ClassId));
            Check(pair.Terms, full.Terms);
            Check(pair.Terms, s.Expression(pair.CharacterId, full.Class.Class).Terms);
            foreach (var p in pair.Pages)
            {
                var page = s.ExpressionPage(pair.CharacterId, pair.ClassId, p.Offset, p.Limit);
                Assert.Equal((pair.CharacterId, pair.ClassId), (page.Character.Id, page.Class.Id));
                Assert.Equal(p.NextOffset, page.Terms.NextOffset); Check(p.Items, page.Terms.Items);
            }
            foreach (var p in pair.Points)
            {
                var q = BigInteger.Parse(p.FieldSize);
                var values = p.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                var digits = p.Character.Select(BigInteger.Parse).ToArray();
                var point = s.Representative(pair.CharacterId, pair.ClassId, q, values, digits);
                var actual = s.Specialize(point);
                Assert.Equal(full.Degree.Evaluate(q), new Rational(actual.Degree));
                Assert.Equal(p.Value.Number(), actual.Value);
                Assert.Equal(actual.Value, actual.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
                Assert.Equal(actual.Value, reopened.Specialize(point).Value);
            }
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
