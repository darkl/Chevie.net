using System.Numerics;
using static Chevie.Tests.SOEvenTermFixture;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class OEvenValueTests
{
    private sealed record Summand(string Coefficient, Exact Theta);
    private sealed record Page(int Offset, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, Dictionary<string, string> Eigenvalues, string[] Character,
        Exact Value, Summand[] Terms);
    private sealed record Payload(string[] Degree, Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Pair(int Row, int Column, int Data);
    private sealed record Catalog(int Rank, int Witt, int Residue, string[] Rows, string[] Columns, Pair[] Pairs);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Payload[] Payloads);
    private static readonly Fixture Oracle = Read<Fixture>("o-even-values.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ReplaysNativeIdsOrderedCoefficientsPhasesAndTermWindows(int index)
    {
        Assert.Equal("892791ded7757462ca32fa365c5282be3c69c1a5", Oracle.Revision);
        var c = Oracle.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.OEven(c.Rank, c.Witt, c.Residue);
        foreach (var pair in c.Pairs)
        {
            var expected = Oracle.Payloads[pair.Data];
            var (row, column) = (c.Rows[pair.Row], c.Columns[pair.Column]);
            var expression = catalog.Expression(row, column);
            Assert.Equal((row, column, c.Residue), (expression.Character.Id, expression.Class.Id, expression.QMod4));
            Assert.Equal(Polynomial(expected.Degree), expression.Degree);
            Assert.Equal(expression.Class.Class.Inputs, expression.Native.Variables);
            Check(expected.Terms, expression.Terms);
            foreach (var page in expected.Pages)
            {
                var actual = catalog.ExpressionPage(row, column, page.Offset, limit: 1);
                Assert.Equal((row, column, c.Residue), (actual.Character.Id, actual.Class.Id, actual.QMod4));
                Assert.Equal(expression.Degree, actual.Degree);
                Assert.Equal(page.NextOffset, actual.Terms.NextOffset);
                Check(page.Items, actual.Terms.Items);
            }
            Assert.Same(expression, catalog.Expression(row, column));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void SpecializesEveryMarkedContributionAndReopensTheImmutablePoint(int index)
    {
        var c = Oracle.Catalogs[index];
        var catalog = new OEvenCharacterCatalog(2 * c.Rank, c.Witt, c.Residue);
        var replay = OrdinaryCharacterSelector.OEven(c.Rank, c.Witt, c.Residue);
        foreach (var pair in c.Pairs)
        {
            var expected = Oracle.Payloads[pair.Data];
            if (expected.Points.Length == 0) continue;
            var (row, column) = (c.Rows[pair.Row], c.Columns[pair.Column]);
            var supplied = catalog.Expression(row, catalog.Class(column).Class);
            Check(expected.Terms, supplied.Terms);
            foreach (var mark in expected.Points)
            {
                var q = BigInteger.Parse(mark.FieldSize);
                var roots = mark.Eigenvalues.ToDictionary(k => k.Key, k => Rational.Parse(k.Value));
                var starts = mark.Character.Select(BigInteger.Parse).ToArray();
                var value = supplied.Specialize(q, roots, starts);
                Assert.Equal(Polynomial(expected.Degree).Evaluate(q), new Rational(value.Degree));
                Assert.Equal(mark.Value.Number(), value.Value);
                Assert.Equal(mark.Terms.Select(t => new SpCharacterContribution(Rational.Parse(t.Coefficient), t.Theta.Number())),
                    value.Terms);
                var snapshot = catalog.Representative(row, column, q, roots, starts);
                roots.Clear();
                Array.Clear(starts);
                Assert.Equal(mark.Eigenvalues.Select(k => (k.Key, Rational.Parse(k.Value))),
                    snapshot.Eigenvalues.Select(k => (k.Key, k.Value)));
                Assert.Equal(mark.Character.Select(BigInteger.Parse), snapshot.Exponents);
                var copy = replay.Specialize(snapshot);
                Assert.Equal(value.Degree, copy.Degree);
                Assert.Equal(value.Value, copy.Value);
                Assert.Equal(value.Terms, copy.Terms);
            }
        }
    }
}
