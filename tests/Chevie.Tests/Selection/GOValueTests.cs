using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GOValueTests
{
    private sealed record Power(JsonElement Argument, string[] Exponent);
    private sealed record Term(string[] Coefficient, JsonElement[] Arguments, Power[] Powers);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, Dictionary<string, string> Eigenvalues, string[] Character, Exact Value);
    private sealed record Payload(string[] Degree, Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Pair(string CharacterId, string ClassId, int Data);
    private sealed record Catalog(int Rank, int Witt, int Residue, Pair[] Pairs);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Payload[] Payloads);
    private static readonly Fixture Oracle = Read<Fixture>("go-values.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesExactOrderedSelectedExpressionsAndAllRecordedTermPages(int index)
    {
        Assert.Equal("63ea83a9ef4ee32df34d10d5e8aa252e7d74962f", Oracle.Revision);
        var s = Oracle.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.GOEven(s.Rank, s.Witt, s.Residue);
        foreach (var pair in s.Pairs)
        {
            var expected = Oracle.Payloads[pair.Data];
            var expression = catalog.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal(pair.CharacterId, expression.Character.Id);
            Assert.Equal(pair.ClassId, expression.Class.Id);
            Assert.Equal(Polynomial(expected.Degree), expression.Degree);
            Check(expected.Terms, expression.Terms);
            Assert.Same(expression, catalog.Expression(pair.CharacterId, pair.ClassId));
            var supplied = catalog.Expression(pair.CharacterId, expression.Class.Class);
            Check(expected.Terms, supplied.Terms);
            Assert.Equal(expression.Class.Class.Inputs, supplied.Variables);
            foreach (var page in expected.Pages)
            {
                var actual = catalog.ExpressionPage(pair.CharacterId, pair.ClassId, page.Offset, page.Limit);
                Assert.Equal(page.NextOffset, actual.Terms.NextOffset);
                Assert.Equal(expression.Degree, actual.Degree);
                Check(page.Items, actual.Terms.Items);
            }
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesExactCyclotomicValuesAndImmutableSelectedPairReplay(int index)
    {
        var s = Oracle.Catalogs[index];
        var catalog = new GOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        var reopened = new GOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        foreach (var pair in s.Pairs)
            foreach (var p in Oracle.Payloads[pair.Data].Points)
            {
                var q = BigInteger.Parse(p.FieldSize);
                var values = p.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                var digits = p.Character.Select(BigInteger.Parse).ToArray();
                var expression = catalog.Expression(pair.CharacterId, pair.ClassId);
                expression.Native.ValidateParameters(q, values, digits);
                var value = expression.Specialize(q, values, digits);
                Assert.Equal(expression.Degree.Evaluate(q).Numerator, value.Degree);
                Assert.Equal(p.Value.Number(), value.Value);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
                var point = catalog.Representative(pair.CharacterId, pair.ClassId, q, values, digits);
                values["mu"] += new Rational(1, 3); digits[^1] += 11;
                Assert.Equal(p.Value.Number(), reopened.Specialize(point).Value);
                Assert.Equal(p.Eigenvalues.Select(p => (p.Key, Rational.Parse(p.Value))), point.Eigenvalues.Select(p => (p.Key, p.Value)));
                Assert.Equal(p.Character.Select(BigInteger.Parse), point.Exponents);
            }
    }

    [Fact]
    public void TermWindowsPreserveTheCompleteBudgetAndReplayScope()
    {
        var s = Oracle.Catalogs.First(c => c.Rank == 2 && c.Witt == 1 && c.Residue == 1);
        var pair = s.Pairs.First(p => Oracle.Payloads[p.Data].Terms.Length >= 2 && Oracle.Payloads[p.Data].Points.Length != 0);
        var p = Oracle.Payloads[pair.Data].Points[0];
        var catalog = OrdinaryCharacterSelector.GOEven(2, 1, 1);
        var q = BigInteger.Parse(p.FieldSize);
        var values = p.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
        var digits = p.Character.Select(BigInteger.Parse).ToArray();
        var point = catalog.Representative(pair.CharacterId, pair.ClassId, q, values, digits);
        Assert.Throws<InvalidOperationException>(() => catalog.ExpressionPage(pair.CharacterId, pair.ClassId, limit: 1, maximumTerms: 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.ExpressionPage(pair.CharacterId, pair.ClassId, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.ExpressionPage(pair.CharacterId, pair.ClassId, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Expression(pair.CharacterId, pair.ClassId, 0));
        Assert.Throws<ArgumentException>(() => catalog.Expression(pair.ClassId, pair.CharacterId));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GOEven(2, -1, 1).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GOEven(2, 1, 3).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GOEven(3, 1, 1).Specialize(point));
        Assert.Throws<NotSupportedException>(() => ((IDictionary<string, Rational>)point.Eigenvalues).Clear());
        Assert.Throws<NotSupportedException>(() => ((IList<BigInteger>)point.Exponents).Clear());
        var e = catalog.Expression(pair.CharacterId, pair.ClassId);
        Assert.Throws<NotSupportedException>(() => ((IList<CharacterArgument>)e.Terms[0].Arguments).Clear());
        Assert.Throws<NotSupportedException>(() => ((IList<GSpCharacterPower>)e.Terms[0].Powers).Clear());
        Assert.Equal(p.Value.Number(), catalog.Specialize(point).Value);
    }

    private static void Check(IReadOnlyList<Term> expected, IReadOnlyList<GOCharacterTerm> actual)
    {
        Assert.Equal(expected.Count, actual.Count);
        foreach (var (a, b) in expected.Zip(actual))
        {
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) GSpValueTests.Argument(x, y);
            Assert.Equal(a.Powers.Length, b.Powers.Count);
            foreach (var (x, y) in a.Powers.Zip(b.Powers))
            {
                GSpValueTests.Argument(x.Argument, y.Argument);
                Assert.Equal(Polynomial(x.Exponent), y.Exponent);
            }
        }
    }
}
