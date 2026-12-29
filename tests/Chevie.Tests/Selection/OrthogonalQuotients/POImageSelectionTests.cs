using System.Numerics;
using static Chevie.Tests.IsometryImageFixture;
using static Chevie.Tests.SOEvenTermFixture;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class POImageSelectionTests
{
    private static readonly Fixture Samples = Read<Fixture>("po-image.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Catalogs.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ScalarOrbitsRetainTheMarkedOLiftOnBothComponents(int index)
    {
        Assert.Equal("c2b5e0797f0fb11f37b659d092ad4627fbb89b21", Samples.Revision);
        var s = Samples.Catalogs[index];
        var image = OrdinaryCharacterSelector.POImageEven(s.Rank, s.Witt, s.Residue);
        var cover = OrdinaryCharacterSelector.OEven(s.Rank, s.Witt, s.Residue);
        var sizes = s.Sizes.Select(BigInteger.Parse).ToArray();
        var rows = image.Characters(limit: s.Characters.Length);
        var columns = image.Classes(limit: s.Classes.Length);
        Assert.Null(rows.NextOffset);
        Assert.Null(columns.NextOffset);
        Assert.Equal(s.Characters.Length, rows.Items.Count);
        Assert.Equal(s.Classes.Length, columns.Items.Count);
        Assert.Equal(cover.GroupOrder, 2 * image.GroupOrder);
        var squares = LaurentPolynomial.Zero;
        foreach (var (r, row) in s.Characters.Zip(rows.Items))
        {
            var expected = Samples.Data[r.Data];
            Assert.Equal((s.Prefix + r.Suffix, r.Label), (row.Id, row.Label));
            Assert.Same(row, image.Character(row.Id));
            var original = cover.Characters(r.Lift, 1).Items.Single();
            Assert.Equal((original.Id, original.Extension), (row.Lift.Id, row.Extension));
            Assert.Equal(expected.Inputs!.Select(i => (i.Name, Polynomial(i.Modulus))), row.Inputs);
            Assert.Equal(expected.Signs!, row.QuadraticSigns);
            Assert.Equal(expected.Weights!, row.ScalarWeights);
            Assert.Equal(Polynomial(expected.Offset!), row.ScalarOffset);
            Assert.Equal(Polynomial(expected.Degree!), row.Degree);
            Assert.Equal(expected.Capacities.Select(c => (c.Degree, c.Sign, c.Quadratic, c.Required, Polynomial(c.Available))),
                row.Capacities);
            CheckCount(row.Id, expected, row.Multiplicity);
            squares += row.Multiplicity * row.Degree.Pow(2);
        }
        Assert.Equal(image.GroupOrder, squares);
        var proper = LaurentPolynomial.Zero;
        var outer = LaurentPolynomial.Zero;
        foreach (var (c, column) in s.Classes.Zip(columns.Items))
        {
            var expected = Samples.Data[c.Data];
            Assert.Equal((s.Prefix + c.Suffix, c.Label), (column.Id, column.Label));
            Assert.Same(column, image.Class(column.Id));
            Assert.Equal(cover.Classes(c.Lift, 1).Items.Single().Id, column.Lift.Id);
            Assert.Equal((c.Component, c.Order, c.FullOrder, c.Fixed, c.Fused), (column.DeterminantSign,
                column.ScalarOrder, column.FullScalarOrder, column.SelfDualFixed, column.FusedOrientations));
            if (column.Lift.Class is OEvenJordanClass.Proper lift)
            {
                Assert.Equal(c.Orientation, lift.Canonical.Orientation.ToString().ToLowerInvariant());
                Assert.NotNull(c.Representatives);
                Assert.Equal(c.Representatives.Length, lift.Representatives.Count);
                foreach (var (a, b) in c.Representatives.Zip(lift.Representatives)) Assert.Equal(a, b);
                proper += column.Multiplicity * column.ClassSize;
            }
            else
            {
                var reversing = Assert.IsType<OEvenJordanClass.Outer>(column.Lift.Class);
                Assert.Equal(c.Alpha, reversing.PositiveDiscriminantSign);
                Assert.Equal(c.Beta, reversing.NegativeDiscriminantSign);
                outer += column.Multiplicity * column.ClassSize;
            }
            Assert.Equal(c.Inputs, column.Inputs.Select(x => x.Name));
            Assert.Equal(expected.Capacities.Select(x => (x.Degree, x.Sign, x.Required, Polynomial(x.Available))),
                column.Capacities);
            Assert.Equal(Polynomial(expected.Centralizer!), column.CentralizerOrder);
            Assert.Equal(image.GroupOrder, column.CentralizerOrder * column.ClassSize);
            Assert.Equal(column.Lift.Class.ClassSize, c.Order * column.ClassSize);
            CheckCount(column.Id, expected, column.Multiplicity);
        }
        Assert.Equal(image.GroupOrder, 2 * proper);
        Assert.Equal(proper, outer);
        foreach (var q in sizes) Assert.Equal(image.ClassCount(q), image.CharacterCount(q));

        void CheckCount(string id, Data data, LaurentPolynomial count)
        {
            Assert.Equal(Polynomial(data.Multiplicity), count);
            foreach (var (q, n) in sizes.Zip(data.Counts)) Assert.Equal(BigInteger.Parse(n), image.Multiplicity(id, q));
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactTermsAndBothTransportedLiftsReplayWithTheSameCliffordChoice(int index)
    {
        var s = Samples.Catalogs[index];
        var image = OrdinaryCharacterSelector.POImageEven(s.Rank, s.Witt, s.Residue);
        var replay = OrdinaryCharacterSelector.POImageEven(s.Rank, s.Witt, s.Residue);
        var cover = OrdinaryCharacterSelector.OEven(s.Rank, s.Witt, s.Residue);
        foreach (var pair in s.Pairs)
        {
            var row = s.Prefix + s.Characters[pair.Row].Suffix;
            var id = s.Prefix + s.Classes[pair.Column].Suffix;
            var expression = image.Expression(row, id);
            Assert.Equal(expression.Character.Degree, expression.Degree);
            Assert.Same(expression, image.Expression(row, id));
            Check(pair.Terms.Select(k => Samples.Atoms[k]), expression.Terms);
            foreach (var page in pair.Pages)
            {
                var view = image.ExpressionPage(row, id, page.Offset, limit: 1);
                Assert.Equal((row, id, s.Residue), (view.Character.Id, view.Class.Id, view.QMod4));
                Assert.Equal(page.NextOffset, view.Terms.NextOffset);
                Check(page.Items.Select(k => Samples.Atoms[k]), view.Terms.Items);
            }
            var otherId = cover.Classes(s.Classes[pair.Column].Opposite, 1).Items.Single().Id;
            foreach (var mark in pair.Points)
            {
                var q = BigInteger.Parse(mark.FieldSize);
                var turns = mark.Eigenvalues.ToDictionary(k => k.Key, k => Rational.Parse(k.Value));
                var digits = mark.Character.Select(BigInteger.Parse).ToArray();
                var point = image.Representative(row, id, q, turns, digits);
                var value = expression.Specialize(q, turns, digits);
                Assert.Equal(mark.Value.Number(), value.Value);
                Assert.Equal(expression.Degree.Evaluate(q).Numerator, value.Degree);
                Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
                Assert.Equal(value.Terms, image.SpecializeLift(point.Lift).Terms);
                var negative = turns.ToDictionary(t => t.Key, t => t.Value + new Rational(1, 2));
                var other = cover.Representative(point.Character.Lift.Id, otherId, q, negative, digits);
                Assert.Equal(value.Value, image.SpecializeLift(other).Value);
                turns.Clear();
                Array.Clear(digits);
                Assert.Equal(mark.Character.Select(BigInteger.Parse), point.Exponents);
                Assert.Equal(mark.Eigenvalues.Count, point.Eigenvalues.Count);
                var reopened = replay.Specialize(point);
                Assert.Equal(value.Value, reopened.Value);
                Assert.Equal(value.Terms, reopened.Terms);
            }
        }
    }
}
