using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class OOddSelectionTests
{
    private sealed record Input(string Name, int? Degree, string[]? Modulus);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Metadata(string Label, Input[] Inputs, string[] Multiplicity, string[] Counts,
        Capacity[] Capacities, string[]? Degree, string[]? Centralizer);
    private sealed record Entry(string Suffix, int? Sign, int Data);
    private sealed record Power(JsonElement Argument, string[] Exponent);
    private sealed record Term(string[] Coefficient, SpTorusFixture.Power[][] Arguments, Power[] Powers);
    private sealed record Page(int Offset, int? NextOffset, int[] Items);
    private sealed record Contribution(string Coefficient, Exact Theta);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues,
        Exact Value, Contribution[] Terms);
    private sealed record Expression(int[] Terms, Page[] Pages, Point[] Evaluations);
    private sealed record Pair(int Row, int Column, int Data);
    private sealed record Catalog(int Rank, int Residue, string Group, string[] Sizes, string Prefix,
        Entry[] Characters, Entry[] Classes, Pair[] Pairs)
    {
        internal OOddCharacterSelector Open() => Group switch
        {
            "O" => OrdinaryCharacterSelector.OOdd(Rank, Residue),
            "PO-image" => OrdinaryCharacterSelector.POImageOdd(Rank, Residue),
            "PSO-image" => OrdinaryCharacterSelector.PSOImageOdd(Rank, Residue),
            _ => throw new InvalidDataException(Group)
        };
    }
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Metadata[] Metadata,
        Expression[] Expressions, Term[] Atoms);
    private static readonly Fixture Oracle = Read<Fixture>("o-odd.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeSignOrderCountsAndCentralizersMatchEachTarget(int index)
    {
        Assert.Equal("952529d6ad27e3e27cf618d2855dde93cb8e0867", Oracle.Revision);
        var sample = Oracle.Catalogs[index];
        var selector = sample.Open();
        var sizes = sample.Sizes.Select(BigInteger.Parse).ToArray();
        var rows = selector.Characters(limit: sample.Characters.Length);
        var columns = selector.Classes(limit: sample.Classes.Length);
        Assert.Null(rows.NextOffset);
        Assert.Null(columns.NextOffset);
        Assert.Equal(sample.Characters.Length, rows.Items.Count);
        Assert.Equal(sample.Classes.Length, columns.Items.Count);
        var squares = LaurentPolynomial.Zero;
        foreach (var (expected, row) in sample.Characters.Zip(rows.Items))
        {
            var m = Check(expected, row.Id, row.Label, row.CentralSign, row.Orthogonal);
            Assert.Same(row, selector.Character(row.Id));
            Assert.Equal(Polynomial(m.Degree!), row.Degree);
            Assert.Equal(Polynomial(m.Multiplicity), row.Multiplicity);
            Assert.Equal(m.Inputs.Select(x => (x.Name, Polynomial(x.Modulus!))), row.Inputs);
            squares += row.Multiplicity * row.Degree.Pow(2);
        }
        Assert.Equal(selector.GroupOrder, squares);
        var mass = LaurentPolynomial.Zero;
        foreach (var (expected, column) in sample.Classes.Zip(columns.Items))
        {
            var m = Check(expected, column.Id, column.Label, column.ScalarSign, column.Orthogonal);
            Assert.Same(column, selector.Class(column.Id));
            Assert.Equal(Polynomial(m.Centralizer!), column.CentralizerOrder);
            Assert.Equal(Polynomial(m.Multiplicity), column.Multiplicity);
            Assert.Equal(m.Inputs.Select(x => (x.Name, (long)x.Degree!.Value)), column.Inputs);
            Assert.Equal(selector.GroupOrder, column.ClassSize * column.CentralizerOrder);
            mass += column.Multiplicity * column.ClassSize;
        }
        Assert.Equal(selector.GroupOrder, mass);
        foreach (var q in sizes) Assert.Equal(selector.ClassCount(q), selector.CharacterCount(q));

        Metadata Check(Entry entry, string id, string label, int? sign, ReciprocalFamily source)
        {
            var m = Oracle.Metadata[entry.Data];
            Assert.Equal(sample.Prefix + entry.Suffix, id);
            Assert.Equal(entry.Sign, sign);
            Assert.Equal(m.Label, source.Label);
            Assert.Equal(entry.Sign == null ? m.Label : $"{m.Label} scalar {entry.Sign}", label);
            Assert.Equal(m.Capacities.Select(c => (c.Degree, c.Sign, c.Required, Polynomial(c.Available))), source.Capacities);
            foreach (var (q, n) in sizes.Zip(m.Counts)) Assert.Equal(BigInteger.Parse(n), selector.Multiplicity(id, q));
            return m;
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void SelectedPowersAndEachSpecializedPhaseKeepTheirNativeOrder(int index)
    {
        var sample = Oracle.Catalogs[index];
        var selector = sample.Open();
        var replay = sample.Open();
        foreach (var pair in sample.Pairs)
        {
            var row = sample.Prefix + sample.Characters[pair.Row].Suffix;
            var column = sample.Prefix + sample.Classes[pair.Column].Suffix;
            var expected = Oracle.Expressions[pair.Data];
            var e = selector.Expression(row, column);
            Assert.Same(e, selector.Expression(row, column));
            Assert.Equal(e.Character.Degree, e.Degree);
            CheckTerms(expected.Terms, e.Terms);
            foreach (var page in expected.Pages)
            {
                var p = selector.ExpressionPage(row, column, page.Offset, limit: 1);
                Assert.Equal((row, column, sample.Residue, e.Degree), (p.Character.Id, p.Class.Id, p.QMod4, p.Degree));
                Assert.Equal(page.NextOffset, p.Terms.NextOffset);
                CheckTerms(page.Items, p.Terms.Items);
            }
            foreach (var mark in expected.Evaluations)
            {
                var q = BigInteger.Parse(mark.FieldSize);
                var roots = mark.Eigenvalues.ToDictionary(t => t.Key, t => Rational.Parse(t.Value));
                var digits = mark.Character.Select(BigInteger.Parse).ToArray();
                var result = e.Specialize(q, roots, digits);
                Assert.Equal(mark.Value.Number(), result.Value);
                Assert.Equal(e.Degree.Evaluate(q).Numerator, result.Degree);
                Assert.Equal(mark.Terms.Select(t => new SpCharacterContribution(Rational.Parse(t.Coefficient),
                    t.Theta.Number())), result.Terms);
                var point = selector.Representative(row, column, q, roots, digits);
                roots.Clear();
                Array.Clear(digits);
                Assert.Equal(mark.Character.Select(BigInteger.Parse), point.Exponents);
                Assert.Equal(mark.Eigenvalues.Count, point.Eigenvalues.Count);
                var reopened = replay.Specialize(point);
                Assert.Equal(result.Value, reopened.Value);
                Assert.Equal(result.Terms, reopened.Terms);
            }
        }
    }

    private static void CheckTerms(int[] indices, IReadOnlyList<OOddCharacterTerm> terms)
    {
        Assert.Equal(indices.Length, terms.Count);
        foreach (var (index, t) in indices.Zip(terms))
        {
            var expected = Oracle.Atoms[index];
            Assert.Equal(Polynomial(expected.Coefficient), t.Coefficient);
            Assert.Equal(expected.Arguments.Length, t.Arguments.Count);
            foreach (var (a, b) in expected.Arguments.Zip(t.Arguments)) Assert.Equal(a.Select(x => x.Value()), b);
            Assert.Equal(expected.Powers.Length, t.Powers.Count);
            foreach (var (a, b) in expected.Powers.Zip(t.Powers))
            {
                GSpValueTests.Argument(a.Argument, b.Argument);
                Assert.Equal(Polynomial(a.Exponent), b.Exponent);
            }
        }
    }
}
