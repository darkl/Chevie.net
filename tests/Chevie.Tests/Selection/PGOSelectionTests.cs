using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class PGOSelectionTests
{
    private sealed record Capacity(int Degree, int Sign, int Quadratic, int Required, string[] Available);
    private sealed record Input(string Name, string[] Modulus);
    private sealed record Variable(string Name, long Degree);
    private sealed record Row(string[] Multiplicity, Capacity[] Capacities, string[] Counts, string[] Degree,
        string[] Offset, string[] Constant, int[] Weights, int[] Signs, Input[] Inputs);
    private sealed record Entry(string Suffix, string Label, int Lift, int Data);
    private sealed record Column(string Suffix, string Label, string[] Multiplicity, Capacity[] Capacities,
        string[] Counts, string Name, string[][] Representatives, string Branch, int Component, int Order,
        bool Fixed, Variable[] Inputs, string[] Centralizer, string[] Size, string[] Fiber);
    private sealed record Multiplier(JsonElement Argument, int Solution, string[] Constant, int[] Weights);
    private sealed record Power(JsonElement Argument, string[] Exponent);
    private sealed record Term(string[] Coefficient, JsonElement[] Arguments, Power[] Powers, Multiplier Multiplier);
    private sealed record Page(int Offset, int? NextOffset, int[] Items);
    private sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues,
        Dictionary<string, string> Transported, Exact Value);
    private sealed record Pair(int Row, int Column, int[] Terms, Page[] Pages, Point[] Points);
    private sealed record Catalog(int Rank, int Witt, int Residue, string Prefix, string[] Sizes,
        Entry[] Characters, Column[] Families, Pair[] Pairs);
    private sealed record Fixture(string Revision, Catalog[] Catalogs, Row[] Rows, Term[] Terms);
    private static readonly Fixture Data = Read<Fixture>("pgo-selection.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactOrderedFamiliesUseTheNativeLiftsAndCenterTrivialPools(int index)
    {
        Assert.Equal("0aff9a341c1a38decd51762a39ba7b89f8077a5a", Data.Revision);
        var s = Data.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.PGOEven(s.Rank, s.Witt, s.Residue);
        var go = OrdinaryCharacterSelector.GOEven(s.Rank, s.Witt, s.Residue);
        var rows = catalog.Characters(limit: s.Characters.Length);
        var columns = catalog.Classes(limit: s.Families.Length);
        Assert.Null(rows.NextOffset);
        Assert.Null(columns.NextOffset);
        Assert.Equal(s.Characters.Length, rows.Items.Count);
        Assert.Equal(s.Families.Length, columns.Items.Count);
        Assert.Equal(rows.Items.Count, rows.Items.Select(r => r.Id).Distinct().Count());
        Assert.Equal(columns.Items.Count, columns.Items.Select(c => c.Id).Distinct().Count());
        var sizes = s.Sizes.Select(BigInteger.Parse).ToArray();
        var mass = LaurentPolynomial.Zero;
        foreach (var (entry, r) in s.Characters.Zip(rows.Items))
        {
            var e = Data.Rows[entry.Data];
            Assert.Equal((s.Prefix + entry.Suffix, entry.Label), (r.Id, r.Label));
            Assert.Same(r, catalog.Character(r.Id));
            Assert.Equal(go.Characters(entry.Lift, 1).Items.Single().Id, r.Lift.Id);
            Assert.Equal(Polynomial(e.Degree), r.Degree);
            Assert.Equal(Polynomial(e.Multiplicity), r.Multiplicity);
            Assert.Equal(Polynomial(e.Offset), r.ScalarOffset);
            Assert.Equal(0, r.MultiplierSolution);
            Assert.Equal(Polynomial(e.Constant), r.MultiplierConstant);
            Assert.Equal(e.Signs, r.QuadraticSigns);
            Assert.Equal(e.Weights, r.ScalarWeights);
            Assert.Equal(e.Inputs.Select(i => (i.Name, Polynomial(i.Modulus))), r.Inputs);
            Assert.Equal(e.Capacities.Select(c => (c.Degree, c.Sign, c.Quadratic, c.Required, Polynomial(c.Available))), r.Capacities);
            foreach (var (q, expected) in sizes.Zip(e.Counts))
                Assert.Equal(BigInteger.Parse(expected), catalog.Multiplicity(r.Id, q));
            mass += r.Multiplicity * r.Degree.Pow(2);
        }
        Assert.Equal(catalog.GroupOrder, mass);
        mass = LaurentPolynomial.Zero;
        var covers = go.Classes(limit: columns.Items.Count).Items;
        foreach (var (entry, column, lift) in s.Families.Zip(columns.Items, covers))
        {
            Assert.Equal((s.Prefix + entry.Suffix, entry.Label), (column.Id, column.Label));
            Assert.Same(column, catalog.Class(column.Id));
            Assert.Equal(lift.Id, column.Lift.Id);
            var c = column.Class;
            Assert.Same(column.Lift.Class, c.Lift);
            Assert.Equal((entry.Name, entry.Component, entry.Order, entry.Fixed),
                (c.Lift.TypeName, c.DeterminantSign, c.ScalarOrder, c.Lift.SelfDualFixed));
            Assert.Equal(entry.Branch, c.MultiplierSquareClass.ToString().ToLowerInvariant());
            Assert.Equal(entry.Representatives.Length, c.Representatives.Count);
            foreach (var (a, b) in entry.Representatives.Zip(c.Representatives)) Assert.Equal(a, b);
            Assert.Equal(entry.Inputs.Select(i => (i.Name, i.Degree)), c.Inputs);
            Assert.Equal(entry.Capacities.Select(a => (a.Degree, a.Sign, a.Required, Polynomial(a.Available))), c.OrbitCapacities);
            Assert.Equal(Polynomial(entry.Multiplicity), column.Multiplicity);
            Assert.Equal(Polynomial(entry.Fiber), c.ScalarFiber);
            Assert.Equal(Polynomial(entry.Size), c.ClassSize);
            Assert.Equal(Polynomial(entry.Centralizer), c.CentralizerOrder);
            Assert.Equal(catalog.GroupOrder, c.ClassSize * c.CentralizerOrder);
            Assert.Equal(lift.Multiplicity, column.Multiplicity * c.ScalarFiber);
            foreach (var (q, expected) in sizes.Zip(entry.Counts))
                Assert.Equal(BigInteger.Parse(expected), catalog.Multiplicity(column.Id, q));
            mass += column.Multiplicity * c.ClassSize;
        }
        Assert.Equal(catalog.GroupOrder, mass);
        foreach (var q in sizes)
            Assert.Equal(catalog.ClassCount(q), catalog.CharacterCount(q));
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void SymbolicDescentAndMarkedValuesAgreeOnBothScalarLifts(int index)
    {
        var s = Data.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.PGOEven(s.Rank, s.Witt, s.Residue);
        var reopened = new PGOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        foreach (var pair in s.Pairs)
        {
            var row = s.Prefix + s.Characters[pair.Row].Suffix;
            var column = s.Prefix + s.Families[pair.Column].Suffix;
            var expression = catalog.Expression(row, column);
            Assert.Same(expression, catalog.Expression(row, column));
            Assert.Equal(expression.Character.Degree, expression.Degree);
            Check(pair.Terms, expression.Terms);
            foreach (var p in pair.Pages)
            {
                var window = catalog.ExpressionPage(row, column, p.Offset, 1);
                Assert.Equal((row, column, s.Residue), (window.Character.Id, window.Class.Id, window.QMod4));
                Assert.Equal(p.NextOffset, window.Terms.NextOffset);
                Check(p.Items, window.Terms.Items);
            }
            foreach (var point in pair.Points)
            {
                var q = BigInteger.Parse(point.FieldSize);
                var digits = point.Character.Select(BigInteger.Parse).ToArray();
                var values = point.Eigenvalues.ToDictionary(x => x.Key, x => Rational.Parse(x.Value));
                var transported = point.Transported.ToDictionary(x => x.Key, x => Rational.Parse(x.Value));
                var snapshot = catalog.Representative(row, column, q, values, digits);
                var value = expression.Specialize(q, values, digits);
                Assert.Equal(point.Value.Number(), value.Value);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
                Assert.Equal(expression.Degree.Evaluate(q).Numerator, value.Degree);
                Assert.Equal(value.Value, catalog.Specialize(row, column, q, transported, digits).Value);
                Assert.Equal(snapshot.MultiplierExponent, catalog.MultiplierExponent(row, q, digits));
                Assert.Equal(value.Value, catalog.SpecializeLift(snapshot.Lift).Value);
                values.Clear();
                if (digits.Length > 0) digits[0]++;
                Assert.Equal(point.Character.Select(BigInteger.Parse), snapshot.Exponents);
                Assert.Equal(value.Value, reopened.Specialize(snapshot).Value);
            }
        }
    }

    private static void Check(int[] expected, IReadOnlyList<PGOCharacterTerm> actual)
    {
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (i, b) in expected.Zip(actual))
        {
            var a = Data.Terms[i];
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
