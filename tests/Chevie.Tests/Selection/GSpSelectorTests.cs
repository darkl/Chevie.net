using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GSpSelectorTests
{
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Input(string Name, long FieldDegree);
    private sealed record Entry(int Index, string Id, string Label, JsonElement Domain, Input[] Inputs,
        string[] Multiplicity, string[] Centralizer, Capacity[] Capacities, string[][] Counts);
    private sealed record Power(JsonElement Argument, string[] Exponent);
    private sealed record Term(string[] Coefficient, JsonElement[] Arguments, Power[] Powers);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, Dictionary<string, string> Eigenvalues, string[] Character,
        string Degree, Exact Value);
    private sealed record Pair(string Name, int Column, string CharacterId, string ClassId, string CharacterLabel,
        string[] Degree, Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, int Residue, bool Complete, int? ClassCount,
        Entry[] Columns, Pair[] Pairs, string[][] Totals);
    private sealed record Fixture(string Revision, Catalog[] Catalogs);
    private static readonly Fixture Data = Read<Fixture>("gsp-selection.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeClassIdentifiersInputsCountsAndRationalRepresentativesMatchPinnedSource(int index)
    {
        Assert.Equal("99d9c70a6a9c1b2b37bf02191a5955286cb2b61e", Data.Revision);
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.GSp(test.Rank, test.Residue);
        var page = selector.Classes(limit: test.Columns.Max(c => c.Index) + 1);
        if (test.Complete)
        {
            Assert.Equal(test.ClassCount, page.Items.Count);
            Assert.Null(page.NextOffset);
        }
        Assert.Equal(page.Items.Count, page.Items.Select(c => c.Id).Distinct().Count());
        foreach (var expected in test.Columns)
        {
            var actual = page.Items[expected.Index];
            Assert.Equal((expected.Id, expected.Label), (actual.Id, actual.Label));
            Assert.Same(actual, selector.Class(expected.Id));
            Assert.Equal(Polynomial(expected.Multiplicity), actual.Multiplicity);
            Assert.Equal(Polynomial(expected.Centralizer), actual.CentralizerOrder);
            Assert.Equal(selector.GroupOrder, actual.ClassSize * actual.CentralizerOrder);
            Assert.Equal(expected.Inputs.Select(i => (i.Name, i.FieldDegree)), actual.Inputs);
            var domain = expected.Domain;
            Assert.Equal(domain.GetProperty("multiplierSquareClass").GetString(),
                actual.MultiplierSquareClass.ToString().ToLowerInvariant());
            var slots = domain.GetProperty("slots").EnumerateArray().ToArray();
            Assert.Equal(slots.Length, actual.Orbits.Count);
            foreach (var (slot, orbit) in slots.Zip(actual.Orbits))
            {
                Assert.Equal((slot.GetProperty("degree").GetInt32(), slot.GetProperty("sign").GetInt32()),
                    (orbit.Degree, orbit.Sign));
                Assert.Equal(slot.GetProperty("partition").Deserialize<int[]>(), orbit.Partition);
            }
            var roots = domain.GetProperty("selfDual").EnumerateArray().ToArray();
            Assert.Equal(roots.Length, actual.Class.SelfDual.Count);
            foreach (var (root, block) in roots.Zip(actual.Class.SelfDual))
            {
                Assert.Equal(root.GetProperty("root").GetString(), block.Root.ToString().ToLowerInvariant());
                Assert.Equal(root.GetProperty("rank").GetInt32(), block.Rank);
                Assert.Equal(root.GetProperty("unipotentLabel").GetString(), block.UnipotentLabel);
            }
            var representatives = domain.GetProperty("representatives").Deserialize<string[][]>()!;
            Assert.Equal(representatives.Length, actual.Representatives.Count);
            foreach (var (a, b) in representatives.Zip(actual.Representatives)) Assert.Equal(a, b);
            var traces = domain.GetProperty("tracePairs").EnumerateArray().ToArray();
            Assert.Equal(traces.Length, actual.Orbits.Count);
            foreach (var (expectedPair, pair) in traces.Zip(actual.TracePairs))
            {
                Assert.Equal(Trace(expectedPair[0]), pair.Element);
                var reciprocal = expectedPair[1].GetProperty("kind").GetString() == "product" ?
                    expectedPair[1].GetProperty("factors").EnumerateArray().ToArray() : [expectedPair[1]];
                Assert.Equal(reciprocal.Select(Trace), pair.Reciprocal);
            }
            Assert.Equal(expected.Capacities.Length, actual.Capacities.Count);
            foreach (var (a, b) in expected.Capacities.Zip(actual.Capacities))
            {
                Assert.Equal((a.Degree, a.Sign, a.Required), (b.Degree, b.Sign, b.Required));
                Assert.Equal(Polynomial(a.Available), b.Available);
            }
            foreach (var field in expected.Counts)
                Assert.Equal(BigInteger.Parse(field[1]), selector.Multiplicity(actual.Id, BigInteger.Parse(field[0])));
        }
        foreach (var field in test.Totals)
        {
            var q = BigInteger.Parse(field[0]);
            Assert.Equal(BigInteger.Parse(field[1]), selector.ClassCount(q));
            Assert.Equal(selector.CharacterCount(q), selector.ClassCount(q));
        }
        var reopened = OrdinaryCharacterSelector.GSp(test.Rank, test.Residue);
        Assert.Equal(test.Columns[0].Id, reopened.Classes(test.Columns[0].Index, 1).Items[0].Id);
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void SelectedExpressionsReplayExactTermsPagesAndMarkedValues(int index)
    {
        var test = Data.Catalogs[index];
        var selector = OrdinaryCharacterSelector.GSp(test.Rank, test.Residue);
        foreach (var pair in test.Pairs)
        {
            var full = selector.Expression(pair.CharacterId, pair.ClassId);
            Assert.Equal(pair.CharacterLabel, full.Character.Label);
            Assert.Same(selector.Character(pair.CharacterId), full.Character);
            Assert.Same(selector.Class(pair.ClassId), full.Class);
            Assert.Same(full.Class.Class, full.Native.Class);
            Assert.Equal(test.Residue, full.QMod4);
            Assert.Equal(Polynomial(pair.Degree), full.Degree);
            Check(pair.Terms, full.Terms);
            foreach (var expected in pair.Pages)
            {
                var actual = selector.ExpressionPage(pair.CharacterId, pair.ClassId, expected.Offset, expected.Limit);
                Assert.Same(full.Character, actual.Character);
                Assert.Same(full.Class, actual.Class);
                Assert.Equal(test.Residue, actual.QMod4);
                Assert.Equal(full.Degree, actual.Degree);
                Assert.Equal(expected.NextOffset, actual.Terms.NextOffset);
                Check(expected.Items, actual.Terms.Items);
            }
            Assert.Same(full, selector.Expression(pair.CharacterId, pair.ClassId));
            foreach (var point in pair.Points)
            {
                var q = BigInteger.Parse(point.FieldSize);
                var turns = point.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
                var digits = point.Character.Select(BigInteger.Parse).ToArray();
                var snapshot = selector.Representative(pair.CharacterId, pair.ClassId, q, turns, digits);
                var actual = selector.Specialize(snapshot);
                Assert.Equal(BigInteger.Parse(point.Degree), actual.Degree);
                Assert.Equal(point.Value.Number(), actual.Value);
                Assert.Equal(actual.Value, actual.Terms.Aggregate(Cyclotomic.Zero, (s, t) => s + t.Contribution));
                Assert.Equal(actual.Value, OrdinaryCharacterSelector.GSp(test.Rank, test.Residue).Specialize(snapshot).Value);
            }
        }
    }

    private static void Check(Term[] expected, IReadOnlyList<GSpCharacterTerm> actual)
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
        }
    }

    private static SpDeterminantPower Trace(JsonElement expression)
    {
        var exponent = 1;
        if (expression.GetProperty("kind").GetString() == "power")
        {
            exponent = expression.GetProperty("exponent").GetInt32();
            expression = expression.GetProperty("value");
        }
        Assert.Equal("eigenvalue", expression.GetProperty("kind").GetString());
        return new(expression.GetProperty("name").GetString(), expression.GetProperty("degree").GetInt64(),
            0, null, null, null, false, exponent);
    }
}
