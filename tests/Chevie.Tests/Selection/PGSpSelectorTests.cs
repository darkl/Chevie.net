using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class PGSpSelectorTests
{
    private sealed record Input(string Name, long? FieldDegree, string[]? Modulus);
    private sealed record Capacity(int Degree, int Sign, int? Quadratic, int Required, string[] Available);
    private sealed record Entry(int Index, string Id, string Label, JsonElement Domain, JsonElement[] Marks,
        Input[] Inputs, Capacity[] Capacities, string[] Multiplicity, string[]? Degree, string[]? Centralizer,
        string[]? Offset, string[]? Constant, string[][] Counts);
    private sealed record Multiplier(JsonElement Argument, int Solution, string[] Constant, int[] Weights);
    private sealed record Power(JsonElement Argument, string[] Exponent);
    private sealed record Term(string[] Coefficient, JsonElement[] Arguments, Power[] Powers, Multiplier Multiplier);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues,
        Dictionary<string, string> Transported, Exact Value);
    private sealed record Pair(int Row, int Column, string CharacterId, string ClassId, string[] Degree,
        Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, int Residue, bool Complete, int RowCount, int ClassCount,
        Entry[] Rows, Entry[] Columns, Pair[] Pairs, string[][] Totals);
    private sealed record Fixture(string Revision, string PreviousRevision, Catalog[] Catalogs);
    private static readonly Fixture Data = Read<Fixture>("pgsp-selection.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactNativeQuotientProfilesStabilizersAndCenterBranchesMatchPinnedSource(int index)
    {
        Assert.Equal("30a4cb03a71fdbf96b6f1a8c6aa1644063a0b32e", Data.Revision);
        Assert.Equal("99d9c70a6a9c1b2b37bf02191a5955286cb2b61e", Data.PreviousRevision);
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.PGSp(test.Rank, test.Residue);
        var rows = selector.Characters(limit: test.Rows.Max(r => r.Index) + 1);
        var columns = selector.Classes(limit: test.Columns.Max(c => c.Index) + 1);
        if (test.Complete)
        {
            Assert.Equal(test.RowCount, rows.Items.Count);
            Assert.Equal(test.ClassCount, columns.Items.Count);
            Assert.Null(rows.NextOffset); Assert.Null(columns.NextOffset);
        }
        Assert.Equal(rows.Items.Count, rows.Items.Select(r => r.Id).Distinct().Count());
        Assert.Equal(columns.Items.Count, columns.Items.Select(c => c.Id).Distinct().Count());
        foreach (var expected in test.Rows)
        {
            var row = rows.Items[expected.Index];
            Assert.Equal((expected.Id, expected.Label), (row.Id, row.Label));
            Assert.Same(row, selector.Character(expected.Id));
            Assert.Equal(Polynomial(expected.Degree!), row.Degree);
            Assert.Equal(Polynomial(expected.Multiplicity), row.Multiplicity);
            Assert.Equal(Polynomial(expected.Offset!), row.ScalarOffset);
            Assert.Equal(Polynomial(expected.Constant!), row.MultiplierConstant);
            Assert.Equal(expected.Domain.GetProperty("multiplier").GetProperty("solution").GetInt32(), row.MultiplierSolution);
            Assert.Equal(expected.Domain.GetProperty("twistStabilizer").GetInt32(), row.TwistStabilizer);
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
            Assert.Same(column, selector.Class(expected.Id));
            Assert.Equal(Polynomial(expected.Multiplicity), column.Multiplicity);
            Assert.Equal(Polynomial(expected.Centralizer!), column.CentralizerOrder);
            Assert.Equal(selector.GroupOrder, column.ClassSize * column.CentralizerOrder);
            Assert.Equal(expected.Domain.GetProperty("scalarOrder").GetInt32(), column.ScalarOrder);
            Assert.Equal(expected.Domain.GetProperty("selfDualFixed").GetBoolean(), column.SelfDualFixed);
            Assert.Equal(expected.Domain.GetProperty("multiplierSquareClass").GetString(),
                column.MultiplierSquareClass.ToString().ToLowerInvariant());
            Assert.Equal(expected.Inputs.Select(i => (i.Name, i.FieldDegree!.Value)), column.Inputs);
            var representatives = expected.Domain.GetProperty("representatives").Deserialize<string[][]>()!;
            Assert.Equal(representatives.Length, column.Representatives.Count);
            foreach (var (a, b) in representatives.Zip(column.Representatives)) Assert.Equal(a, b);
            var roots = expected.Domain.GetProperty("selfDual").EnumerateArray().ToArray();
            Assert.Equal(roots.Length, column.Lift.SelfDual.Count);
            foreach (var (a, b) in roots.Zip(column.Lift.SelfDual))
                Assert.Equal((a.GetProperty("root").GetString(), a.GetProperty("rank").GetInt32(),
                    a.GetProperty("unipotentLabel").GetString()), (b.Root.ToString().ToLowerInvariant(), b.Rank, b.UnipotentLabel));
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
    public void ExactProjectedTermsAndTransportedScalarLiftsReplayThroughSelectedIds(int index)
    {
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.PGSp(test.Rank, test.Residue);
        foreach (var pair in test.Pairs)
        {
            var expression = selector.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal(Polynomial(pair.Degree), expression.Degree);
            Check(pair.Terms, expression.Terms);
            foreach (var expected in pair.Pages)
            {
                var page = selector.ExpressionPage(pair.CharacterId, pair.ClassId, expected.Offset, expected.Limit);
                Assert.Equal((pair.CharacterId, pair.ClassId, test.Residue),
                    (page.Character.Id, page.Class.Id, page.QMod4));
                Assert.Equal(expected.NextOffset, page.Terms.NextOffset);
                Check(expected.Items, page.Terms.Items);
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
                Assert.Equal(point.Value.Number(), value.Value);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (s, t) => s + t.Contribution));
                Assert.Equal(value.Value, OrdinaryCharacterSelector.PGSp(test.Rank, test.Residue).Specialize(snapshot).Value);
                Assert.Equal(value.Value, selector.Specialize(pair.CharacterId, pair.ClassId, q,
                    point.Transported.ToDictionary(p => p.Key, p => Rational.Parse(p.Value)), digits).Value);
            }
        }
    }

    private static void Check(Term[] expected, IReadOnlyList<PGSpCharacterTerm> actual)
    {
        Assert.Equal(expected.Length, actual.Count);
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
            Assert.Equal(a.Multiplier.Solution, b.Multiplier.Solution);
            Assert.Equal(a.Multiplier.Weights, b.Multiplier.Weights);
            Assert.Equal(Polynomial(a.Multiplier.Constant), b.Multiplier.Constant);
            GSpValueTests.Argument(a.Multiplier.Argument, b.Multiplier.Argument);
        }
    }
}
