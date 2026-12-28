using System.Numerics;
using static Chevie.Tests.GOOddTests;

namespace Chevie.Tests;

public class GOOddIndependentTests
{
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void GOThreeAtThreeIsS4TimesTheActualScalarGroup(bool special)
    {
        var s = Open(special, 1, 3);
        var rows = s.Characters(limit: 100).Items.Where(r => s.Multiplicity(r.Id, 3) > 0).ToArray();
        var columns = s.Classes(limit: 100).Items.Where(c => s.Multiplicity(c.Id, 3) > 0).ToArray();
        Assert.Equal(5, rows.Length); Assert.Equal(5, columns.Length);
        Assert.Equal(new Rational(48), s.GroupOrder.Evaluate(3));
        // SO(3,3)=PGL(2,3)=S4. In native order: 4, 2.1.1, 2.2, 1^4, 3.1.
        int[][] expected = [[0, 0, 2, 2, -1], [-1, 1, -1, 3, 0], [1, 1, 1, 1, 1], [1, -1, -1, 3, 0], [-1, -1, 1, 1, 1]];
        for (var i = 0; i < 5; i++) for (var j = 0; j < 5; j++) foreach (var scalar in new[] { 0, 1 })
                {
                    var marks = new Dictionary<string, Rational> { ["c"] = new(scalar, 2) };
                    if (j == 0) marks["x1"] = new(1, 4);
                    var digits = i == 0 ? new BigInteger[] { 1, 1 } : new BigInteger[] { 1 };
                    Assert.Equal((Cyclotomic)(scalar == 0 ? expected[i][j] : -expected[i][j]),
                        s.Specialize(rows[i].Id, columns[j].Id, 3, marks, digits).Value);
                }
        // c=-1 has multiplier c²=1, but an odd scalar character has value -degree.
        var identity = columns.Single(c => c.Class.OrthogonalClass.Positive.Partition.Count == 3 &&
            c.Class.OrthogonalClass.Positive.Partition.All(x => x == 1));
        foreach (var r in rows)
        {
            var digits = r.Orbits.Count == 0 ? new BigInteger[] { 1 } : new BigInteger[] { 1, 1 };
            Assert.Equal(-r.Degree.Evaluate(3) * Cyclotomic.One, s.Specialize(r.Id, identity.Id, 3,
                new Dictionary<string, Rational> { ["c"] = new(1, 2) }, digits).Value);
        }
    }

    [Theory]
    [InlineData(false, 1, 5)]
    [InlineData(true, 1, 9)]
    [InlineData(false, 2, 3)]
    [InlineData(true, 2, 5)]
    public void ScalarClassMassAndDegreeSquaresHaveTheDirectProductNormalization(bool special, int rank, int q)
    {
        var s = Open(special, rank, q % 4);
        var rows = s.Characters(limit: 10000).Items; var columns = s.Classes(limit: 10000).Items;
        Assert.Equal(s.GroupOrder.Evaluate(q), rows.Aggregate(Rational.Zero, (sum, r) =>
            sum + new Rational(s.Multiplicity(r.Id, q)) * r.Degree.Evaluate(q).Pow(2)));
        Assert.Equal(s.GroupOrder.Evaluate(q), columns.Aggregate(Rational.Zero, (sum, c) =>
            sum + new Rational(s.Multiplicity(c.Id, q)) * c.ClassSize.Evaluate(q)));
        foreach (var c in columns) Assert.Equal(c.Class.OrthogonalClass.ClassSize, c.ClassSize);
        Assert.Equal(s.CharacterCount(q), s.ClassCount(q));
    }

    [Fact]
    public void NonprimeFieldScalarPhasesAndImmutableReplayRemainExact()
    {
        var s = Open(false, 1, 1);
        var row = s.Characters(limit: 100).Items.Single(r => r.Orbits.Count == 0 && r.NegativeSymbol == null && r.Degree == LaurentPolynomial.One);
        var column = s.Classes(limit: 100).Items.Single(c => c.Class.OrthogonalClass.Positive.Partition.Count == 3 &&
            c.Class.OrthogonalClass.Positive.Partition.All(p => p == 1));
        var turns = new Dictionary<string, Rational> { ["c"] = new(1, 8) }; var digits = new BigInteger[] { 1 };
        var point = s.Representative(row.Id, column.Id, 9, turns, digits);
        turns["c"] = new(1, 7); digits[0] = 0;
        Assert.Equal(new Rational(1, 8), point.Eigenvalues["c"]); Assert.Equal(BigInteger.One, point.Exponents[0]);
        Assert.Equal(Cyclotomic.RootOfUnity(8), Open(false, 1, 1).Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => Open(true, 1, 1).Specialize(point));
        Assert.Throws<ArgumentException>(() => Open(false, 2, 1).Specialize(point));
        Assert.Throws<ArgumentException>(() => Open(false, 1, 3).Specialize(point));
    }

    [Fact]
    public void ScalarAndSOConstraintsAreCheckedBeforeReturningAnEmptyValue()
    {
        var s = Open(false, 2, 3);
        var row = s.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Degree: 2, Sign: 1 }]);
        var col = s.Classes(limit: 1).Items[0];
        var expression = s.Expression(row.Id, col.Id); Assert.Empty(expression.Terms);
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 6), ["x2"] = new(1, 3), ["c"] = new(1, 6) };
        Assert.Equal(Cyclotomic.Zero, expression.Specialize(7, turns, [1, 1]).Value);
        Assert.Throws<ArgumentException>(() => expression.Specialize(7, new Dictionary<string, Rational>(turns) { ["c"] = new(1, 5) }, [1, 1]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(7, new Dictionary<string, Rational>(turns) { ["x2"] = new(5, 6) }, [1, 1]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(7, turns, [8, 1]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(7, turns, [1]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(7, new Dictionary<string, Rational>(turns) { ["C"] = turns["c"] }, [1, 1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.Specialize(5, turns, [1, 1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => s.Expression(row.Id, col.Id, 0));
        Assert.Throws<ArgumentException>(() => s.Character(col.Id));
        Assert.Throws<ArgumentException>(() => s.Expression(row.Id, new GOOddJordanClass(new SOOddJordanClass(3, [], new(1, 1, "11")))));
    }
}
