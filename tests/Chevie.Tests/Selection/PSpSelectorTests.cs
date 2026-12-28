using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class PSpSelectorTests
{
    private sealed record Input(string Name, long? FieldDegree, string[]? Modulus);
    private sealed record Capacity(int Degree, int Sign, int? Quadratic, int Required, string[] Available);
    private sealed record Entry(int Index, string Id, string Label, JsonElement Domain, JsonElement[] Marks,
        Input[] Inputs, Capacity[] Capacities, string[] Multiplicity, string[]? Degree, string[]? Centralizer,
        string[]? Offset, string[][] Counts);
    private sealed record Monomial(int TwicePower, Exact Coefficient);
    private sealed record Quadratic(string Orbit, string[] Exponent);
    private sealed record Term(Monomial[] Coefficient, SpTorusFixture.Power[][] Arguments, Quadratic[] Quadratic);
    private sealed record Page(int Offset, int Limit, int CoreSign, int? NextOffset, Term[] Items);
    private sealed record Result(Exact A, Exact B, string Radicand);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues,
        Dictionary<string, string>? Transported, Result Value);
    private sealed record Pair(int Row, int Column, string CharacterId, string ClassId, string[] Degree,
        int CoreSign, Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, int Residue, bool Complete, int RowCount, int ClassCount,
        Entry[] Rows, Entry[] Columns, Pair[] Pairs, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs);
    private static readonly Fixture Data = Read<Fixture>("psp-selection.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedFiniteImageProfilesAndCentralSignsMatchPinnedSource(int index)
    {
        Assert.Equal("3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6", Data.Revision);
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.PSp(test.Rank, test.Residue);
        var rows = selector.Characters(limit: test.Rows.Max(r => r.Index) + 1);
        var columns = selector.Classes(limit: test.Columns.Max(c => c.Index) + 1);
        if (test.Complete)
        {
            Assert.Equal(test.RowCount, rows.Items.Count); Assert.Null(rows.NextOffset);
            Assert.Equal(test.ClassCount, columns.Items.Count); Assert.Null(columns.NextOffset);
        }
        Assert.Equal(rows.Items.Count, rows.Items.Select(r => r.Id).Distinct().Count());
        Assert.Equal(columns.Items.Count, columns.Items.Select(c => c.Id).Distinct().Count());
        foreach (var expected in test.Rows)
        {
            var row = rows.Items[expected.Index];
            Assert.Equal((expected.Id, expected.Label), (row.Id, row.Label));
            Assert.Same(row, selector.Character(row.Id));
            Assert.Equal(Polynomial(expected.Degree!), row.Degree);
            Assert.Equal(Polynomial(expected.Multiplicity), row.Multiplicity);
            Assert.Equal(Polynomial(expected.Offset!), row.ScalarOffset);
            Assert.Equal(expected.Domain.GetProperty("weights").Deserialize<int[]>(), row.ScalarWeights);
            var slots = expected.Domain.GetProperty("slots").EnumerateArray().ToArray();
            Assert.Equal(slots.Select(s => s.GetProperty("quadratic").GetInt32()), row.QuadraticSigns);
            Assert.Equal(expected.Inputs.Select(i => (i.Name, Polynomial(i.Modulus!))), row.Inputs);
            var marks = expected.Marks[0];
            var positive = marks.GetProperty("positive").Deserialize<int[][]>()!;
            Assert.Equal(positive[0], row.PositiveSymbol.Upper); Assert.Equal(positive[1], row.PositiveSymbol.Lower);
            var negative = marks.GetProperty("negative").Deserialize<int[][]>()!;
            if (negative.Length == 0) Assert.Null(row.NegativeSymbol);
            else
            {
                Assert.NotNull(row.NegativeSymbol);
                Assert.Equal(negative[0], row.NegativeSymbol.Upper); Assert.Equal(negative[1], row.NegativeSymbol.Lower);
            }
            Assert.Equal(expected.Capacities.Length, row.Capacities.Count);
            foreach (var (a, b) in expected.Capacities.Zip(row.Capacities))
            {
                Assert.Equal((a.Degree, a.Sign, a.Quadratic!.Value, a.Required), (b.Degree, b.Sign, b.Quadratic, b.Required));
                Assert.Equal(Polynomial(a.Available), b.Available);
            }
            foreach (var field in expected.Counts)
                Assert.Equal(BigInteger.Parse(field[1]), selector.Multiplicity(row.Id, BigInteger.Parse(field[0])));
        }
        foreach (var expected in test.Columns)
        {
            var column = columns.Items[expected.Index];
            Assert.Equal((expected.Id, expected.Label), (column.Id, column.Label));
            Assert.Same(column, selector.Class(column.Id));
            Assert.Equal(Polynomial(expected.Multiplicity), column.Multiplicity);
            Assert.Equal(Polynomial(expected.Centralizer!), column.CentralizerOrder);
            Assert.Equal(selector.GroupOrder, column.ClassSize * column.CentralizerOrder);
            Assert.Equal(expected.Domain.GetProperty("scalarOrder").GetInt32(), column.ScalarOrder);
            Assert.Equal(expected.Domain.GetProperty("selfDualFixed").GetBoolean(), column.SelfDualFixed);
            Assert.Equal(expected.Inputs.Select(i => (i.Name, i.FieldDegree!.Value)), column.Inputs);
            var representatives = expected.Domain.GetProperty("representatives").Deserialize<string[][]>()!;
            Assert.Equal(representatives.Length, column.Representatives.Count);
            foreach (var (a, b) in representatives.Zip(column.Representatives)) Assert.Equal(a, b);
            var roots = expected.Domain.GetProperty("selfDual").EnumerateArray().ToArray();
            Assert.Equal(roots.Length, column.Lift.SelfDual.Count);
            foreach (var (a, b) in roots.Zip(column.Lift.SelfDual))
                Assert.Equal((a.GetProperty("root").GetString(), a.GetProperty("rank").GetInt32(),
                    a.GetProperty("unipotentLabel").GetString()), (b.Root == 1 ? "plus" : "minus", b.Rank, b.UnipotentLabel));
            foreach (var field in expected.Counts)
                Assert.Equal(BigInteger.Parse(field[1]), selector.Multiplicity(column.Id, BigInteger.Parse(field[0])));
        }
        foreach (var field in test.Totals)
        {
            var q = BigInteger.Parse(field[0]);
            Assert.Equal(BigInteger.Parse(field[1]), selector.CharacterCount(q));
            Assert.Equal(BigInteger.Parse(field[2]), selector.ClassCount(q));
            Assert.Equal(selector.CharacterCount(q), selector.ClassCount(q));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactOrderedTermsGaussFactorsAndNegatedMarksReplayThroughPublicIds(int index)
    {
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.PSp(test.Rank, test.Residue);
        foreach (var pair in test.Pairs)
        {
            var expression = selector.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal(Polynomial(pair.Degree), expression.Degree);
            Assert.Equal(pair.CoreSign, expression.CoreCentralSign);
            Check(pair.Terms, expression.Terms, test.Residue);
            foreach (var expected in pair.Pages)
            {
                var page = selector.ExpressionPage(pair.CharacterId, pair.ClassId, expected.Offset, expected.Limit);
                Assert.Equal((pair.CharacterId, pair.ClassId, test.Residue),
                    (page.Character.Id, page.Class.Id, page.QMod4));
                Assert.Equal(expected.NextOffset, page.Terms.NextOffset);
                Check(expected.Items, page.Terms.Items, test.Residue);
            }
            Assert.Same(expression, selector.Expression(pair.CharacterId, pair.ClassId));
            foreach (var point in pair.Points)
            {
                var q = BigInteger.Parse(point.FieldSize);
                var turns = point.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                var digits = point.Character.Select(BigInteger.Parse).ToArray();
                var snapshot = selector.Representative(pair.CharacterId, pair.ClassId, q, turns, digits);
                var value = selector.Specialize(snapshot);
                Assert.Equal(expression.Degree.Evaluate(q), new Rational(value.Degree));
                Check(point.Value, value.Value);
                Assert.Equal(value.Value, OrdinaryCharacterSelector.PSp(test.Rank, test.Residue).Specialize(snapshot).Value);
                if (point.Transported is { } transported)
                    Assert.Equal(value.Value, selector.Specialize(pair.CharacterId, pair.ClassId, q,
                        transported.ToDictionary(p => p.Key, p => Rational.Parse(p.Value)), digits).Value);
            }
        }
    }

    private static void Check(Result expected, CyclotomicRadicalValue actual)
    {
        Assert.Equal(expected.A.Number(), actual.Constant);
        Assert.Equal(expected.B.Number(), actual.RadicalCoefficient);
        Assert.Equal(long.Parse(expected.Radicand), actual.Radicand);
    }

    private static void Check(Term[] expected, IReadOnlyList<SpInvolutionTerm> actual, int residue)
    {
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (a, b) in expected.Zip(actual))
        {
            var coefficients = a.Coefficient.ToDictionary(m => m.TwicePower, m => m.Coefficient.Number());
            var imaginary = residue == 3 ? Cyclotomic.RootOfUnity(4) : Cyclotomic.One;
            for (var j = 0; j <= Math.Max(b.RationalPart.Degree, b.GaussCoefficient.Degree); j++)
            {
                if (!b.RationalPart[j].IsZero)
                { Assert.Equal<Cyclotomic>(b.RationalPart[j], coefficients[2 * j]); coefficients.Remove(2 * j); }
                if (!b.GaussCoefficient[j].IsZero)
                { Assert.Equal(b.GaussCoefficient[j] * imaginary, coefficients[2 * j + 1]); coefficients.Remove(2 * j + 1); }
            }
            Assert.Empty(coefficients);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) Assert.Equal(x.Select(p => p.Value()), y);
            Assert.Equal(a.Quadratic.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))), b.QuadraticPowers);
        }
    }
}
