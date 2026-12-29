using System.Numerics;

namespace Chevie.Tests;

public class OEvenValueIndependentTests
{
    [Theory]
    [InlineData(1, 25, 1152)]
    [InlineData(-1, 22, 1440)]
    public void FourSpaceRowsOverThreeSatisfyExactCharacterOrthogonality(int witt, int count, int order)
    {
        var catalog = OrdinaryCharacterSelector.OEven(2, witt, qMod4: 3);
        var rows = catalog.Characters(limit: 64).Items.SelectMany(r =>
            Starts(r.Orbits).Select(k => (r.Id, Digits: k))).ToArray();
        var columns = catalog.Classes(limit: 64).Items.SelectMany(c =>
            Starts(c.Class.Orbits).Select(k => (c.Id, Size: c.Class.ClassSize.Evaluate(3),
                Roots: k.Select((x, i) => (c.Class.Orbits[i].Name,
                    Turn: new Rational(x, c.Class.Orbits[i].Modulus.Evaluate(3).Numerator)))
                    .ToDictionary(x => x.Name, x => x.Turn)))).ToArray();
        Assert.Equal(count, rows.Length);
        Assert.Equal(count, columns.Length);
        var values = rows.Select(r => columns.Select(c =>
            catalog.Specialize(r.Id, c.Id, 3, c.Roots, r.Digits).Value).ToArray()).ToArray();
        for (var i = 0; i < count; i++)
        for (var j = 0; j <= i; j++)
        {
            var sum = Cyclotomic.Zero;
            for (var k = 0; k < count; k++)
                sum += columns[k].Size * values[i][k] * values[j][k].Conjugate();
            Assert.Equal<Cyclotomic>(i == j ? order : 0, sum);
        }

        // Frobenius and inversion on C2, C4, C8 and C10. C2 has no
        // noncentral pair, C4 only one. The length-four orbits in C8
        // and C10 start at 1 and at 1,2 respectively.
        static BigInteger[][] Starts(IReadOnlyList<ReciprocalOrbit> orbits) => orbits switch
        {
            [] => [[]],
            [{ Degree: 1, Sign: -1 }] => [[1]],
            [{ Degree: 2, Sign: 1 }] => [[1]],
            [{ Degree: 2, Sign: -1 }] => [[1], [2]],
            _ => []
        };
    }

    [Theory]
    [InlineData(1, 3)]
    [InlineData(-1, 3)]
    [InlineData(1, 9)]
    [InlineData(-1, 9)]
    public void ReflectionTracesSeparateNormAndDeterminantInBothForms(int witt, int q)
    {
        var catalog = OrdinaryCharacterSelector.OEven(2, witt, q % 4);
        var t = LaurentPolynomial.Variable;
        var rows = catalog.Characters(limit: 64).Items.Where(r => r.Orbits.Count == 0 &&
            (r.Degree == LaurentPolynomial.One || r.Degree == t.Pow(2))).ToArray();
        Assert.Equal(8, rows.Length);
        // The singular lines in the fixed three-space form a conic of q+1
        // points. The constant row contributes 1. In the split case the two
        // ruling summands are exchanged, so the Steinberg extension gives q.
        // A reflection has spinor norm equal to its reflecting line's norm.
        foreach (var beta in new[] { 1, -1 })
        {
            var c = catalog.ClassCatalog().ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"), beta);
            foreach (var r in rows)
            {
                var sign = (int)r.Extension * (r.Orthogonal.SpinorTwist ? beta : 1);
                var expected = sign * (r.Degree == LaurentPolynomial.One ? LaurentPolynomial.One : t);
                var expression = catalog.Expression(r.Id, c);
                Assert.Equal(expected, Assert.Single(expression.Terms).Coefficient);
                Assert.Equal<Cyclotomic>(expected.Evaluate(q),
                    expression.Specialize(q, new Dictionary<string, Rational>(), []).Value);
            }
        }
    }

    [Fact]
    public void TheTwoRulingsInduceOneRowOnBothVeryEvenFrames()
    {
        var catalog = OrdinaryCharacterSelector.OEven(2);
        var row = catalog.Characters(limit: 64).Items.Single(r =>
            r.Orthogonal.Positive is { Rank: 2, IsDegenerate: true } && r.Orthogonal.Negative == null);
        Assert.Equal(OEvenExtension.Induced, row.Extension);
        // A nonidentity unipotent in one factor fixes one point in its
        // ruling and all q+1 in the other. Removing both constants gives q.
        foreach (var name in new[] { "11,2", "2,11" })
        {
            var label = catalog.ClassCatalog().ClassInfo([], new SOEvenBlock(2, 1, name));
            Assert.True(label.FusedOrientations);
            var result = catalog.Expression(row.Id, label);
            Assert.Equal(LaurentPolynomial.Variable, Assert.Single(result.Terms).Coefficient);
            Assert.Equal<Cyclotomic>(9, result.Specialize(9, new Dictionary<string, Rational>(), []).Value);
        }
    }

    [Fact]
    public void AZeroOnTheReversingComponentStillValidatesBothDomains()
    {
        var catalog = OrdinaryCharacterSelector.OEven(2);
        var row = catalog.Characters(limit: 1).Items.Single();
        var column = catalog.ClassCatalog(determinantSign: -1).ClassTypes.First(f =>
            f.Class.Orbits is [{ Degree: 1, Sign: 1 }]);
        var value = catalog.Expression(row.Id, column.Id);
        Assert.Empty(value.Terms);
        var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 8) };
        var point = catalog.Representative(row.Id, column.Id, 9, roots, [1, 2]);
        Assert.Equal(Cyclotomic.Zero, catalog.Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => value.Specialize(9, roots, [1, -1]));
        Assert.Throws<ArgumentException>(() => value.Specialize(9, roots, [0, 2]));
        Assert.Throws<ArgumentException>(() => value.Specialize(9, roots, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => value.Specialize(3, roots, [1, 2]));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.OEven(2, -1).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.OEven(2, 1, 3).Specialize(point));
        var wrong = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase) { ["X1"] = new(1, 8) };
        Assert.Throws<ArgumentException>(() => value.Specialize(9, wrong, [1, 2]));
        roots["x1"] = new(1, 10);
        Assert.Throws<ArgumentException>(() => value.Native.ValidateParameters(9, roots, [1, 2]));
        Assert.Throws<ArgumentException>(() => catalog.Expression(row.Id, new OEvenClassCatalog(4, -1).ClassTypes.First().Class));
        Assert.Throws<ArgumentException>(() => catalog.Expression(row.Id, new OEvenClassCatalog(4, 1, 3).ClassTypes.First().Class));
    }

    [Fact]
    public void InductionPreservesEightFreeArgumentsAndChecksTheTotalWindowBudget()
    {
        var catalog = OrdinaryCharacterSelector.OEven(2);
        var row = Assert.Single(catalog.Characters(limit: 1).Items);
        var column = Assert.Single(catalog.Classes(limit: 1).Items);
        var result = catalog.Expression(row.Id, column.Id);
        Assert.Equal(8, result.Terms.Count);
        Assert.Throws<InvalidOperationException>(() =>
            catalog.ExpressionPage(row.Id, column.Id, limit: 1, maximumTerms: 7));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.ExpressionPage(row.Id, column.Id, offset: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.ExpressionPage(row.Id, column.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Expression(row.Id, column.Id, maximumTerms: 0));
        var values = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(2, 8) };
        var data = catalog.Representative(row.Id, column.Id, 9, values, [1, 2]);
        var z = Cyclotomic.RootOfUnity(8);
        // The two transported frames sum the two permutations and all
        // independent signs of the determinant arguments.
        var expected = (z + z.Pow(-1)) * (z.Pow(4) + z.Pow(-4)) + (z.Pow(2) + z.Pow(-2)).Pow(2);
        Assert.Equal(expected, catalog.Specialize(data).Value);
        Assert.Equal(expected, result.Specialize(9, values, [9, -6]).Value);
    }
}
