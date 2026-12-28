using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpCharacteristicTwoValueTests
{
    private sealed record Term(string[] Coefficient, SpTorusFixture.Power[][] Arguments);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues, Exact Value);
    private sealed record Pair(int Row, int Column, string CharacterId, string ClassId, string[] Degree,
        Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, Pair[] Pairs);
    private sealed record Fixture(string Revision, Catalog[] Catalogs);
    private static readonly Fixture Data = Read<Fixture>("sp-characteristic-two-values.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactOrdinaryTermsAndMarkedValuesMatchThePinnedPublicSelector(int index)
    {
        Assert.Equal("3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6", Data.Revision);
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(test.Rank);
        var reopened = OrdinaryCharacterSelector.SpCharacteristicTwo(test.Rank);
        foreach (var pair in test.Pairs)
        {
            var selected = selector.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal((pair.CharacterId, pair.ClassId), (selected.Character.Id, selected.Class.Id));
            Assert.Equal(Polynomial(pair.Degree), selected.Degree);
            Check(pair.Terms, selected.Terms);
            Assert.Same(selected, selector.Expression(pair.CharacterId, pair.ClassId));
            var supplied = test.Rank > 4 ? selected.Native : selector.Expression(pair.CharacterId, selected.Class.Class);
            Assert.Equal(selected.Degree, supplied.Degree);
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
                Assert.Equal(selected.Degree.Evaluate(q), new Rational(actual.Degree));
                Assert.Equal(point.Value.Number(), actual.Value);
                Assert.Equal(actual.Value, actual.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
                Assert.Equal(actual.Value, supplied.Specialize(q, values, digits).Value);
                if (test.Rank <= 4) Assert.Equal(actual.Value, reopened.Specialize(marked).Value);
            }
        }
    }

    private static void Check(Term[] expected, IReadOnlyList<SpCharacterTerm> actual)
    {
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (a, b) in expected.Zip(actual))
        {
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) Assert.Equal(x.Select(p => p.Value()), y);
        }
    }
}
