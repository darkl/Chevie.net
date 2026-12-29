using System.Numerics;
using static Chevie.Tests.ProjectiveOrthogonalFixture;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class PSOSelectionTests
{
    private static readonly Fixture Data = Read<Fixture>("pso-selection.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Data.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactOrderedFamiliesUseTheNativeLiftsAndCenterTrivialPools(int index)
    {
        Assert.Equal("757b97acffbc8475539b0c9904ef0e317461a08c", Data.Revision);
        var s = Data.Catalogs[index];
        var catalog = OrdinaryCharacterSelector.PSOEven(s.Rank, s.Witt, s.Residue);
        var gso = OrdinaryCharacterSelector.GSOEven(s.Rank, s.Witt, s.Residue);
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
            Assert.Equal(gso.Characters(entry.Lift, 1).Items.Single().Id, r.Lift.Id);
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
        foreach (var (entry, column) in s.Families.Zip(columns.Items))
        {
            var lift = gso.Classes(entry.Lift, 1).Items.Single();
            Assert.Equal((s.Prefix + entry.Suffix, entry.Label), (column.Id, column.Label));
            Assert.Same(column, catalog.Class(column.Id));
            Assert.Equal(lift.Id, column.Lift.Id);
            var c = column.Class;
            Assert.Same(column.Lift.Class, c.Lift);
            Assert.Equal((entry.Name, entry.FullOrder, entry.Order, entry.Fixed, entry.Fused),
                (c.Lift.SourceName, c.FullScalarOrder, c.ScalarOrder, c.Lift.SelfDualFixed, c.FusedOrientations));
            Assert.Equal(entry.Orientation, c.Orientation.ToString().ToLowerInvariant());
            Assert.Equal(entry.Fused ? 2 : 1, column.Lifts.Count);
            if (entry.Fused)
            {
                Assert.Equal(gso.Classes(entry.Lift + 1, 1).Items.Single().Id, column.Lifts[1].Id);
                Assert.Equal(SOOrientation.Odd, column.Lifts[1].Class.Orientation);
            }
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
            Assert.Equal(column.Lifts.Count * lift.Multiplicity, column.Multiplicity * c.ScalarFiber);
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
        var catalog = OrdinaryCharacterSelector.PSOEven(s.Rank, s.Witt, s.Residue);
        var reopened = new PSOCharacterCatalog(2 * s.Rank, s.Witt, s.Residue);
        var gso = OrdinaryCharacterSelector.GSOEven(s.Rank, s.Witt, s.Residue);
        foreach (var pair in s.Pairs)
        {
            var row = s.Prefix + s.Characters[pair.Row].Suffix;
            var column = s.Prefix + s.Families[pair.Column].Suffix;
            var expression = catalog.Expression(row, column);
            Assert.Same(expression, catalog.Expression(row, column));
            Assert.Equal(expression.Character.Degree, expression.Degree);
            Check(Data, pair.Terms, expression.Terms);
            foreach (var p in pair.Pages)
            {
                var window = catalog.ExpressionPage(row, column, p.Offset, 1);
                Assert.Equal((row, column, s.Residue), (window.Character.Id, window.Class.Id, window.QMod4));
                Assert.Equal(p.NextOffset, window.Terms.NextOffset);
                Check(Data, p.Items, window.Terms.Items);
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
                if (expression.Class.Class.FusedOrientations)
                {
                    var other = expression.Class.Lifts[1];
                    var odd = gso.Representative(snapshot.Lift.Character.Id, other.Id, q, values, snapshot.Lift.Exponents);
                    Assert.Equal(value.Value, catalog.SpecializeLift(odd).Value);
                }
                values.Clear();
                if (digits.Length > 0) digits[0]++;
                Assert.Equal(point.Character.Select(BigInteger.Parse), snapshot.Exponents);
                Assert.Equal(value.Value, reopened.Specialize(snapshot).Value);
            }
        }
    }
}
