using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SOEvenSelectorTests
{
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Input(string Name, string[]? Modulus);
    private sealed record Entry(int Index, string Id, string Label, JsonElement Domain, JsonElement Symbols,
        string[] Multiplicity, string[]? Degree, string[]? Centralizer, Capacity[] Capacities, Input[] Inputs,
        FieldCount[] Counts);
    private sealed record FieldCount(string FieldSize, string Count);
    private sealed record Power(string Orbit, string[] Exponent);
    private sealed record Term(string[] Coefficient, SpTorusFixture.Power[][] Arguments, Power[] Powers);
    private sealed record Page(int Offset, int Limit, int? NextOffset, Term[] Items);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues, Exact Value);
    private sealed record Pair(int Row, int Column, string CharacterId, string ClassId, string[] Degree,
        Term[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, int Witt, int Residue, int RowCount, int ClassCount,
        Entry[] Rows, Entry[] Columns, Pair[] Pairs);
    private static readonly Catalog[] Samples = Read<Catalog>("so-even-selector.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesNativeOrderedIdentifiersCountsAndCompressedClassRepresentatives(int index)
    {
        var s = Samples[index];
        var selector = OrdinaryCharacterSelector.SOEven(s.Rank, s.Witt, s.Residue);
        var rows = selector.Characters(limit: s.Rows.Max(e => e.Index) + 1);
        var columns = selector.Classes(limit: s.Columns.Max(e => e.Index) + 1);
        if (s.Rank < 5)
        {
            Assert.Equal(s.RowCount, rows.Items.Count);
            Assert.Equal(s.ClassCount, columns.Items.Count);
            Assert.Null(rows.NextOffset);
            Assert.Null(columns.NextOffset);
        }
        foreach (var e in s.Rows)
        {
            var row = rows.Items[e.Index];
            Assert.Equal((e.Id, e.Label), (row.Id, row.Label));
            CheckCore(e.Domain, "positive", row.Positive);
            CheckCore(e.Domain, "negative", row.Negative);
            Assert.Equal(e.Domain.GetProperty("spinorTwist").GetBoolean(), row.SpinorTwist);
            Assert.Equal(Optional(e.Domain, "orientation"), row.Orientation?.ToString().ToLowerInvariant());
            Assert.Equal<int?>(Optional(e.Domain, "constituent") switch { "+" => 0, "-" => 1, _ => null }, row.Constituent);
            foreach (var (name, actual) in new[] { ("positive", row.PositiveSymbol), ("negative", row.NegativeSymbol) })
            {
                var beta = e.Symbols.GetProperty(name).Deserialize<int[][]>()!;
                Assert.Equal(beta[0], actual.Upper);
                Assert.Equal(beta[1], actual.Lower);
            }
            Assert.Equal(Polynomial(e.Degree!), row.Degree);
            Assert.Equal(Polynomial(e.Multiplicity), row.Multiplicity);
            Assert.Equal(e.Inputs.Select(i => i.Name), row.Orbits.Select(o => o.Name));
            foreach (var (input, orbit) in e.Inputs.Zip(row.Orbits)) Assert.Equal(Polynomial(input.Modulus!), orbit.Modulus);
            CheckCounts(e, row.Capacities, selector.Multiplicity);
        }
        foreach (var e in s.Columns)
        {
            var column = columns.Items[e.Index];
            Assert.Equal((e.Id, e.Label), (column.Id, column.Label));
            Assert.Equal(Polynomial(e.Centralizer!), column.CentralizerOrder);
            Assert.Equal(Polynomial(e.Multiplicity), column.Multiplicity);
            Assert.Equal(e.Inputs.Select(i => i.Name), column.Orbits.Select(o => o.Name));
            Assert.Equal(e.Domain.GetProperty("orientation").GetString(), column.Class.Orientation.ToString().ToLowerInvariant());
            var expected = e.Domain.GetProperty("representatives").Deserialize<string[][]>()!;
            Assert.Equal(expected.Length, column.Representatives.Count);
            foreach (var (a, b) in expected.Zip(column.Representatives))
                Assert.Equal(a, new[] { b.PlusOne, b.MinusOne }.OfType<string>());
            var tracePairs = e.Domain.GetProperty("tracePairs").EnumerateArray().ToArray();
            Assert.Equal(tracePairs.Length, column.Orbits.Count);
            foreach (var (expectedPair, actualPair) in tracePairs.Zip(column.TracePairs))
            {
                Assert.Equal(Trace(expectedPair[0]), actualPair.Element);
                Assert.Equal(Trace(expectedPair[1]), actualPair.Reciprocal);
            }
            CheckCounts(e, column.Capacities, selector.Multiplicity);
        }
        var replay = OrdinaryCharacterSelector.SOEven(s.Rank, s.Witt, s.Residue);
        Assert.Equal(s.Rows[0].Id, replay.Characters(s.Rows[0].Index, 1).Items[0].Id);
        Assert.Equal(s.Columns[0].Id, replay.Classes(s.Columns[0].Index, 1).Items[0].Id);
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ReplaysExactPagedCoefficientsPhasesAndMarkedValuesThroughTheCommonEntryPoint(int index)
    {
        var s = Samples[index];
        var selector = OrdinaryCharacterSelector.SOEven(s.Rank, s.Witt, s.Residue);
        foreach (var p in s.Pairs)
        {
            var f = selector.Expression(p.CharacterId, p.ClassId);
            Assert.Equal(Polynomial(p.Degree), f.Degree);
            Assert.Equal(s.Residue, f.QMod4);
            Check(p.Terms, f.Terms);
            foreach (var expected in p.Pages)
            {
                var page = selector.ExpressionPage(p.CharacterId, p.ClassId, expected.Offset, expected.Limit);
                Assert.Equal((p.CharacterId, p.ClassId, s.Residue), (page.Character.Id, page.Class.Id, page.QMod4));
                Assert.Equal(f.Degree, page.Degree);
                Assert.Equal(expected.NextOffset, page.Terms.NextOffset);
                Check(expected.Items, page.Terms.Items);
            }
            Assert.Same(f, selector.Expression(p.CharacterId, p.ClassId));
            foreach (var point in p.Points)
            {
                var q = BigInteger.Parse(point.FieldSize);
                var turns = point.Eigenvalues.ToDictionary(k => k.Key, k => Rational.Parse(k.Value));
                var exponents = point.Character.Select(BigInteger.Parse).ToArray();
                var compressed = selector.Representative(p.CharacterId, p.ClassId, q, turns, exponents);
                var value = selector.Specialize(compressed);
                Assert.Equal(f.Degree.Evaluate(q), new Rational(value.Degree));
                Assert.Equal(point.Value.Number(), value.Value);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (a, t) => a + t.Contribution));
            }
        }
        var first = s.Pairs[0];
        var reopened = OrdinaryCharacterSelector.SOEven(s.Rank, s.Witt, s.Residue);
        Check(first.Terms, reopened.Expression(first.CharacterId, first.ClassId).Terms);
    }

    private static string? Optional(JsonElement element, string name) =>
        element.TryGetProperty(name, out var value) ? value.GetString() : null;

    private static void CheckCore(JsonElement domain, string name, SOEvenFixedCharacter? actual)
    {
        if (!domain.TryGetProperty(name, out var expected)) { Assert.Null(actual); return; }
        Assert.NotNull(actual);
        Assert.Equal(expected.GetProperty("rank").GetInt32(), actual.Rank);
        Assert.Equal(expected.GetProperty("form").GetString() == "split" ? 1 : -1, actual.WittSign);
        Assert.Equal(expected.GetProperty("characterIndex").GetInt32(), actual.CharacterIndex);
        Assert.Equal(expected.GetProperty("degenerate").GetBoolean(), actual.IsDegenerate);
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

    private static void CheckCounts(Entry e, IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> capacities,
        Func<string, BigInteger, BigInteger> count)
    {
        Assert.Equal(e.Capacities.Length, capacities.Count);
        foreach (var (a, b) in e.Capacities.Zip(capacities))
        {
            Assert.Equal((a.Degree, a.Sign, a.Required), (b.Degree, b.Sign, b.Required));
            Assert.Equal(Polynomial(a.Available), b.Available);
        }
        foreach (var c in e.Counts) Assert.Equal(BigInteger.Parse(c.Count), count(e.Id, BigInteger.Parse(c.FieldSize)));
    }

    private static void Check(Term[] expected, IReadOnlyList<SOEvenCharacterTerm> actual)
    {
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (a, b) in expected.Zip(actual))
        {
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient);
            Assert.False(b.QuadraticMinusOne);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) Assert.Equal(x.Select(p => p.Value()), y);
            Assert.Equal(a.Powers.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))), b.QuadraticPowers);
        }
    }
}
