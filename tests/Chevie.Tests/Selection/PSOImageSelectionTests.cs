using System.Numerics;
using static Chevie.Tests.SOEvenTermFixture;
using static Chevie.Tests.SymbolicFixture;
using Capacity = Chevie.Tests.ProjectiveOrthogonalFixture.Capacity;
using Input = Chevie.Tests.ProjectiveOrthogonalFixture.Input;

namespace Chevie.Tests;

public class PSOImageSelectionTests
{
    private sealed record Data(string[] Multiplicity, string[] Counts, Capacity[] Capacities,
        string[]? Degree, int[]? Signs, int[]? Weights, string[]? Offset, Input[]? Inputs, string[]? Centralizer);
    private sealed record Row(string Suffix, string Label, int Lift, int Data);
    private sealed record Column(string Suffix, string Label, int Lift, int Data, int Opposite, bool Fixed,
        int Order, int FullOrder, bool Fused, string Orientation, string[][] Representatives, string[] Inputs);
    private sealed record Page(int Offset, int? NextOffset, int[] Items);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues, Exact Value);
    private sealed record Pair(int Row, int Column, int[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, int Witt, int Residue, string Prefix, string[] Sizes,
        Row[] Characters, Column[] Classes, Pair[] Pairs);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Data[] Data, Term[] Atoms);
    private static readonly Fixture Samples = Read<Fixture>("pso-image.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void NativeOrderAndIndividualSOFieldsSurviveNegation(int index)
    {
        Assert.Equal("757b97acffbc8475539b0c9904ef0e317461a08c", Samples.Revision);
        var s = Samples.Catalogs[index];
        var image = OrdinaryCharacterSelector.PSOImageEven(s.Rank, s.Witt, s.Residue);
        var so = OrdinaryCharacterSelector.SOEven(s.Rank, s.Witt, s.Residue);
        Assert.Equal(so.GroupOrder, 2 * image.GroupOrder);
        var rows = image.Characters(limit: s.Characters.Length);
        var columns = image.Classes(limit: s.Classes.Length);
        Assert.Null(rows.NextOffset);
        Assert.Null(columns.NextOffset);
        Assert.Equal(s.Characters.Length, rows.Items.Count);
        Assert.Equal(s.Classes.Length, columns.Items.Count);
        var sizes = s.Sizes.Select(BigInteger.Parse).ToArray();
        var mass = LaurentPolynomial.Zero;
        foreach (var (entry, row) in s.Characters.Zip(rows.Items))
        {
            var d = Samples.Data[entry.Data];
            Assert.Equal((s.Prefix + entry.Suffix, entry.Label), (row.Id, row.Label));
            Assert.Same(row, image.Character(row.Id));
            Assert.Equal(so.Characters(entry.Lift, 1).Items.Single().Id, row.Lift.Id);
            Assert.Equal(Polynomial(d.Degree!), row.Degree);
            Assert.Equal(Polynomial(d.Multiplicity), row.Multiplicity);
            Assert.Equal(Polynomial(d.Offset!), row.ScalarOffset);
            Assert.Equal(d.Signs!, row.QuadraticSigns);
            Assert.Equal(d.Weights!, row.ScalarWeights);
            Assert.Equal(d.Inputs!.Select(i => (i.Name, Polynomial(i.Modulus))), row.Inputs);
            Assert.Equal(d.Capacities.Select(c => (c.Degree, c.Sign, c.Quadratic, c.Required, Polynomial(c.Available))),
                row.Capacities);
            foreach (var (q, count) in sizes.Zip(d.Counts))
                Assert.Equal(BigInteger.Parse(count), image.Multiplicity(row.Id, q));
            mass += row.Multiplicity * row.Degree.Pow(2);
        }
        Assert.Equal(image.GroupOrder, mass);
        mass = LaurentPolynomial.Zero;
        foreach (var (entry, column) in s.Classes.Zip(columns.Items))
        {
            var d = Samples.Data[entry.Data];
            Assert.Equal((s.Prefix + entry.Suffix, entry.Label), (column.Id, column.Label));
            Assert.Same(column, image.Class(column.Id));
            Assert.Equal(so.Classes(entry.Lift, 1).Items.Single().Id, column.Lift.Id);
            Assert.Equal((entry.Order, entry.FullOrder, entry.Fused, entry.Fixed),
                (column.ScalarOrder, column.FullScalarOrder, column.FusedOrientations, column.SelfDualFixed));
            Assert.Equal(entry.Orientation, column.Orientation.ToString().ToLowerInvariant());
            Assert.Equal(entry.Representatives.Length, column.Representatives.Count);
            foreach (var (a, b) in entry.Representatives.Zip(column.Representatives))
                Assert.Equal(a, new[] { b.PlusOne, b.MinusOne }.OfType<string>());
            Assert.Equal(entry.Inputs, column.Inputs.Select(i => i.Name));
            Assert.Equal(d.Capacities.Select(c => (c.Degree, c.Sign, c.Required, Polynomial(c.Available))),
                column.Capacities);
            Assert.Equal(Polynomial(d.Multiplicity), column.Multiplicity);
            Assert.Equal(Polynomial(d.Centralizer!), column.CentralizerOrder);
            Assert.Equal(image.GroupOrder, column.ClassSize * column.CentralizerOrder);
            Assert.Equal(column.Lift.ClassSize, column.ScalarOrder * column.ClassSize);
            foreach (var (q, count) in sizes.Zip(d.Counts))
                Assert.Equal(BigInteger.Parse(count), image.Multiplicity(column.Id, q));
            mass += column.Multiplicity * column.ClassSize;
        }
        Assert.Equal(image.GroupOrder, mass);
        foreach (var q in sizes) Assert.Equal(image.CharacterCount(q), image.ClassCount(q));
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedTermsAndMarkedValuesAgreeForBothSOLifts(int index)
    {
        var s = Samples.Catalogs[index];
        var image = OrdinaryCharacterSelector.PSOImageEven(s.Rank, s.Witt, s.Residue);
        var reopened = OrdinaryCharacterSelector.PSOImageEven(s.Rank, s.Witt, s.Residue);
        var so = OrdinaryCharacterSelector.SOEven(s.Rank, s.Witt, s.Residue);
        foreach (var pair in s.Pairs)
        {
            var row = s.Prefix + s.Characters[pair.Row].Suffix;
            var column = s.Prefix + s.Classes[pair.Column].Suffix;
            var e = image.Expression(row, column);
            Assert.Same(e, image.Expression(row, column));
            Assert.Equal(e.Character.Degree, e.Degree);
            Check(pair.Terms.Select(i => Samples.Atoms[i]), e.Terms);
            foreach (var page in pair.Pages)
            {
                var result = image.ExpressionPage(row, column, page.Offset, 1);
                Assert.Equal((row, column, s.Residue), (result.Character.Id, result.Class.Id, result.QMod4));
                Assert.Equal(page.NextOffset, result.Terms.NextOffset);
                Check(page.Items.Select(i => Samples.Atoms[i]), result.Terms.Items);
            }
            var other = so.Classes(s.Classes[pair.Column].Opposite, 1).Items.Single();
            foreach (var p in pair.Points)
            {
                var q = BigInteger.Parse(p.FieldSize);
                var turns = p.Eigenvalues.ToDictionary(x => x.Key, x => Rational.Parse(x.Value));
                var digits = p.Character.Select(BigInteger.Parse).ToArray();
                var point = image.Representative(row, column, q, turns, digits);
                var value = e.Specialize(q, turns, digits);
                Assert.Equal(p.Value.Number(), value.Value);
                Assert.Equal(e.Degree.Evaluate(q).Numerator, value.Degree);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
                var negative = turns.ToDictionary(x => x.Key, x => x.Value + new Rational(1, 2));
                var opposite = so.Representative(e.Character.Lift.Id, other.Id, q, negative, digits);
                Assert.Equal(value.Value, image.SpecializeLift(opposite).Value);
                turns.Clear();
                if (digits.Length > 0) digits[0]++;
                Assert.Equal(p.Character.Select(BigInteger.Parse), point.Exponents);
                Assert.Equal(value.Value, reopened.Specialize(point).Value);
            }
        }
    }
}
