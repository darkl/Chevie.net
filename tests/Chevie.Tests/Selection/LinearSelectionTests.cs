using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class LinearSelectionTests
{
    private sealed record Slot(int Degree, int[] Partition, string Character, string[] Modulus,
        string Orbit, long FieldDegree, int? NormToDegree);
    private sealed record Capacity(int Degree, int Required, string[] Available);
    private sealed record Family(string CharacterId, string ClassId, string Label, string[] Degree,
        string[] Centralizer, string[] Multiplicity, Capacity[] Capacities, Slot[] Slots);
    private sealed record Term(string[] Coefficient, GUNormPower[][] Arguments);
    private sealed record Example(int Row, int Column, Term[] Terms);
    private sealed record Catalog(string Kind, int Dimension, Family[] Families, Example[] Examples);

    private static readonly Catalog[] Catalogs = JsonSerializer.Deserialize<Catalog[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "linear-selection.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<string, int> Cases
    {
        get
        {
            var cases = new TheoryData<string, int>();
            foreach (var c in Catalogs) cases.Add(c.Kind, c.Dimension);
            return cases;
        }
    }

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ReproducesPrimaryFamiliesAndOrderedExpressions(string kind, int dimension)
    {
        var reference = Catalogs.Single(c => c.Kind == kind && c.Dimension == dimension);
        if (kind == "gl")
        {
            var gl = OrdinaryCharacterSelector.GL(dimension);
            CheckFamilies(reference, gl.Characters().Items, gl.Classes().Items,
                (slot, label, factors, i) => CheckSlot(slot, label.Primary[i], factors[i]));
            foreach (var pair in reference.Examples)
            {
                var r = reference.Families[pair.Row].CharacterId;
                var c = reference.Families[pair.Column].ClassId;
                var expression = gl.Expression(r, c);
                Assert.Equal(Polynomial(reference.Families[pair.Row].Degree), expression.Degree);
                var terms = ReadPages(expression.Terms, offset => gl.ExpressionPage(r, c, offset, 2).Terms);
                Assert.Equal(pair.Terms.Length, terms.Count);
                for (var j = 0; j < pair.Terms.Length; j++)
                {
                    var term = terms[j];
                    CheckTerm(pair.Terms[j], term.Coefficient, term.Arguments.Select(a => a.Select(p =>
                        new GUNormPower(p.Orbit, p.OrbitDegree, p.NormDegree, 0, p.FrobeniusPower, p.Exponent))));
                }
            }
        }
        else
        {
            var gu = OrdinaryCharacterSelector.GU(dimension);
            CheckFamilies(reference, gu.Characters().Items, gu.Classes().Items,
                (slot, label, factors, i) => CheckSlot(slot, label.Primary[i], factors[i]));
            foreach (var pair in reference.Examples)
            {
                var r = reference.Families[pair.Row].CharacterId;
                var c = reference.Families[pair.Column].ClassId;
                var expression = gu.Expression(r, c);
                Assert.Equal(Polynomial(reference.Families[pair.Row].Degree), expression.Degree);
                var terms = ReadPages(expression.Terms, offset => gu.ExpressionPage(r, c, offset, 2).Terms);
                Assert.Equal(pair.Terms.Length, terms.Count);
                for (var j = 0; j < pair.Terms.Length; j++)
                {
                    var term = terms[j];
                    CheckTerm(pair.Terms[j], term.Coefficient, term.Arguments);
                }
            }
        }
    }

    private static List<T> ReadPages<T>(IReadOnlyList<T> full, Func<int, OrdinaryPage<T>> read)
    {
        var terms = new List<T>();
        for (var offset = 0; offset <= full.Count; offset += 2)
        {
            var page = read(offset);
            Assert.Equal<int?>(offset + 2 < full.Count ? offset + 2 : null, page.NextOffset);
            terms.AddRange(page.Items);
        }
        Assert.Equal(full, terms);
        return terms;
    }

    private static void CheckTerm(Term expected, LaurentPolynomial coefficient,
        IEnumerable<IEnumerable<GUNormPower>> arguments)
    {
        Assert.Equal(Polynomial(expected.Coefficient), coefficient);
        Assert.Equal(expected.Arguments, arguments.Select(a => a.ToArray()).ToArray());
    }

    private static void CheckSlot(Slot s, GLPrimary x, GLCharacterFactor k)
    {
        Assert.Equal((s.Orbit, s.Degree, s.Character, s.Degree), (x.Orbit, x.Degree, k.Character, k.Degree));
        Assert.Equal(s.Partition, x.Partition);
        Assert.Equal(s.Partition, k.Partition);
        Assert.Equal(Polynomial(s.Modulus), k.Modulus);
    }

    private static void CheckSlot(Slot s, GUPrimary x, GUCharacterFactor k)
    {
        Assert.Equal((s.Orbit, s.Degree, s.Character, s.Degree), (x.Orbit, x.Degree, k.Character, k.Degree));
        Assert.Equal((s.FieldDegree, s.NormToDegree), (x.FieldDegree, x.NormToDegree));
        Assert.Equal(s.Partition, x.Partition);
        Assert.Equal(s.Partition, k.Partition);
        Assert.Equal(Polynomial(s.Modulus), k.Modulus);
    }

    private static void CheckFamilies<TFactor, TClass>(Catalog catalog,
        IReadOnlyList<LinearCharacterFamily<TFactor>> rows, IReadOnlyList<LinearClassFamily<TClass>> columns,
        Action<Slot, TClass, IReadOnlyList<TFactor>, int> check)
    {
        Assert.Equal(catalog.Families.Length, rows.Count);
        Assert.Equal(rows.Count, columns.Count);
        for (var i = 0; i < rows.Count; i++)
        {
            var family = catalog.Families[i];
            var row = rows[i];
            var column = columns[i];
            Assert.Equal((family.CharacterId, family.ClassId), (row.Id, column.Id));
            Assert.Equal(Polynomial(family.Degree), row.Degree);
            Assert.Equal(Polynomial(family.Centralizer), column.CentralizerOrder);
            foreach (LinearFamily item in new LinearFamily[] { row, column })
            {
                Assert.Equal(family.Label, item.Label);
                Assert.Equal(Polynomial(family.Multiplicity), item.Multiplicity);
                Assert.Equal(family.Capacities.Select(c => (c.Degree, c.Required, Polynomial(c.Available))),
                    item.Capacities.Select(c => (c.Degree, c.Required, c.Available)));
            }
            Assert.Equal(family.Slots.Length, row.Factors.Count);
            for (var j = 0; j < family.Slots.Length; j++)
                check(family.Slots[j], column.Class, row.Factors, j);
        }
    }

    [Fact]
    public void IndependentPagesAllowReplayAndRespectTheExpansionBudget()
    {
        var picker = OrdinaryCharacterSelector.GL(5);
        var rows = picker.Characters();
        Assert.Equal(32, rows.NextOffset);
        var tail = picker.Characters(offset: 32);
        Assert.Null(tail.NextOffset);
        Assert.Equal(10, tail.Items.Count);
        Assert.Empty(picker.Classes(offset: 42).Items);
        var column = picker.Classes(offset: 41, limit: 1).Items.Single();
        var fresh = OrdinaryCharacterSelector.GL(5);
        var expression = fresh.Expression(tail.Items[^1].Id, column.Id);
        Assert.Equal(5, expression.Terms.Count);
        Assert.Equal("5:[1]", expression.Class.TypeName);
        Assert.Equal(rows.Items[0].Id, picker.Characters(limit: 1).Items.Single().Id);
        Assert.Throws<InvalidOperationException>(() =>
            OrdinaryCharacterSelector.GL(5, maximumTerms: 4).Expression(tail.Items[^1].Id, column.Id));
    }

    [Fact]
    public void PrincipalSeriesKeepsDistinctInputsAndCountsOnlyRealizableFamilies()
    {
        var gl = OrdinaryCharacterSelector.GL(2);
        var row = gl.Characters(limit: 1).Items.Single();
        var column = gl.Classes(limit: 1).Items.Single();
        var pair = gl.Expression(row.Id, column.Id);
        Assert.Equal([(0, 1)], pair.DistinctOrbitPairs);
        Assert.Equal([("x2", "x1", 0)], pair.Class.OrbitConditions);
        Assert.Equal(BigInteger.Zero, gl.Multiplicity(row.Id, 2));
        Assert.Equal(new BigInteger(6), gl.Multiplicity(column.Id, 5));
        Assert.Throws<ArgumentOutOfRangeException>(() => gl.Multiplicity(row.Id, 6));
    }

    [Fact]
    public void RejectsWrongGroupsSidesForgedLabelsAndInvalidWindows()
    {
        var gl = OrdinaryCharacterSelector.GL(2);
        var row = gl.Characters().Items[0].Id;
        var column = gl.Classes().Items[0].Id;
        Assert.Throws<ArgumentException>(() => gl.Expression(row, row));
        Assert.Throws<ArgumentException>(() => gl.Expression(row + "x", column));
        Assert.Throws<ArgumentException>(() => gl.Expression(row.Replace("/0/", "/1/"), column));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GU(2).Expression(row, column));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GL(3).Expression(row, column));
        Assert.Throws<ArgumentOutOfRangeException>(() => gl.Classes(limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => gl.Classes(int.MaxValue, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => gl.Characters(offset: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.GU(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.GL(1, maximumTerms: 0));
    }
}
