using System.Numerics;

namespace Chevie.Tests;

public class SOEvenValueIndependentTests
{
    [Fact]
    public void NativeProductCharactersSeparateTheTwoVeryEvenClasses()
    {
        var catalog = new SOEvenCharacterCatalog(4);
        var pair = catalog.Characters(limit: 64).Items.Where(r => r.Positive is { Rank: 2, IsDegenerate: true } && r.Negative == null).ToArray();
        var classes = new[] { "11,2", "2,11" }.Select(name => new SOEvenJordanClass(4, 1, [], new(2, 1, name))).ToArray();
        var q = LaurentPolynomial.Variable;
        for (var r = 0; r < 2; r++)
        for (var c = 0; c < 2; c++)
        {
            var f = catalog.Expression(pair[r].Id, classes[c]);
            Assert.Equal(q, f.Degree);
            Assert.Empty(f.Branches);
            Assert.Equal(r == c ? q : LaurentPolynomial.Zero,
                f.Terms.Aggregate(LaurentPolynomial.Zero, (a, t) => a + t.Coefficient));
            var (degree, value, terms) = f.Specialize(3, new Dictionary<string, Rational>(), []);
            Assert.Equal(3, degree);
            Assert.Equal<Cyclotomic>(r == c ? 3 : 0, value);
            Assert.Equal(value, terms.Aggregate(Cyclotomic.Zero, (a, t) => a + t.Contribution));
        }
    }

    [Fact]
    public void MixedLineLeviRetainsOppositeNonuniformCorrectionsAndBothResidues()
    {
        var catalog = new SOEvenCharacterCatalog(6);
        var pair = catalog.Characters(limit: 200).Items.Where(r =>
            r.Positive is { Rank: 1, WittSign: 1 } && r.Negative is { Rank: 1, WittSign: 1 } &&
            r.Factors is [{ Degree: 1, Sign: 1 }]).ToArray();
        Assert.Equal(2, pair.Length);
        var label = new SOEvenJordanClass(6, 1, [new(1, 1, 1)], new(2, 1, "2,2(11)"));
        var expressions = pair.Select(row => catalog.Expression(row.Id, label)).ToArray();
        var q = LaurentPolynomial.Variable;
        for (var i = 0; i < 2; i++)
        {
            var correction = expressions[i].Terms.Where(t => t.QuadraticMinusOne).ToArray();
            Assert.Equal(2, correction.Length);
            Assert.All(correction, t => {
                Assert.Equal((i == 0 ? q : -q) * new Rational(1, 2), t.Coefficient);
                Assert.Empty(t.QuadraticPowers);
            });
            Assert.Equal(new[] { 1, -1 }, correction.Select(t => t.Arguments[0].Single().Exponent));
            Assert.Equal(new[] { 1, 3 }, expressions[i].Branches.Select(b => b.QMod4));
        }
        foreach (var field in new[] { 7, 9 })
        {
            var marks = new Dictionary<string, Rational> { ["x1"] = new(1, field - 1) };
            var a = expressions[0].Specialize(field, marks, [1]);
            var b = expressions[1].Specialize(field, marks, [1]);
            var z = Cyclotomic.RootOfUnity(field - 1);
            Assert.Equal((field % 4 == 1 ? field : -field) * (z + z.Conjugate()), a.Value - b.Value);
            Assert.NotEqual(a.Value, b.Value);
        }
    }

    [Theory]
    [InlineData(4, 1)] [InlineData(4, -1)]
    [InlineData(6, 1)] [InlineData(6, -1)]
    [InlineData(8, 1)] [InlineData(8, -1)]
    public void PurePositiveDualRowsRecoverTheExistingUnipotentTable(int dimension, int witt)
    {
        var catalog = new SOEvenCharacterCatalog(dimension, witt);
        var table = witt == 1 ? UnipotentValues.SOPlus(dimension) : UnipotentValues.SOMinus(dimension);
        var native = Enumerable.Range(0, table.RowNames.Count).Select(i => new SOEvenFixedCharacter(dimension / 2, witt, i)).ToArray();
        var rows = catalog.Characters(limit: 2000).Items.Where(r => r.Positive?.Rank == dimension / 2 && r.Negative == null).ToArray();
        Assert.Equal(table.RowNames.Count, rows.Length);
        var classes = table.ColumnNames.Select(name => new SOEvenJordanClass(dimension, witt, [],
            new(dimension / 2, witt, name))).ToArray();
        foreach (var row in rows)
        {
            var index = row.Positive!.CharacterIndex;
            if (row.Orientation == SOOrientation.Odd)
                index = Enumerable.Range(0, native.Length).Single(i => i != index &&
                    native[i].Symbol.Upper.SequenceEqual(row.PositiveSymbol.Upper) &&
                    native[i].Symbol.Lower.SequenceEqual(row.PositiveSymbol.Lower));
            for (var c = 0; c < table.ColumnNames.Count; c++)
            {
                var f = catalog.Expression(row.Id, classes[c]);
                Assert.All(f.Terms, t => { Assert.False(t.QuadraticMinusOne); Assert.Empty(t.QuadraticPowers); });
                Assert.Equal(table[index, c], f.Terms.Aggregate(LaurentPolynomial.Zero, (a, t) => a + t.Coefficient));
            }
        }
    }

    [Fact]
    public void ValidatesBothMarkedDomainsAndCatalogScopeBeforeAZeroValue()
    {
        var catalog = new SOEvenCharacterCatalog(4);
        var row = catalog.Characters(limit: 64).Items.First(r => r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var nonsplit = new SOEvenJordanClass(4, 1, [new(1, -1, 1, 1)], orientation: SOOrientation.Even);
        var f = catalog.Expression(row.Id, nonsplit);
        Assert.Empty(f.Terms);
        var point = new Dictionary<string, Rational> { ["x1"] = new(1, 8) };
        Assert.Equal(Cyclotomic.Zero, f.Specialize(7, point, [1, 2]).Value);
        Assert.Throws<ArgumentException>(() => f.Specialize(7, point, [1, 5]));
        Assert.Throws<ArgumentException>(() => f.Specialize(7, point, [1, 3]));
        Assert.Throws<ArgumentException>(() => f.Specialize(7, new Dictionary<string, Rational> { ["x1"] = new(1, 6) }, [1, 2]));
        Assert.Throws<ArgumentException>(() => f.Specialize(7, new Dictionary<string, Rational> { ["X1"] = new(1, 8) }, [1, 2]));
        Assert.Throws<ArgumentException>(() => f.Specialize(7, point, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.Specialize(4, point, [1, 2]));
        Assert.Throws<ArgumentException>(() => catalog.Expression(row.Id + "x", nonsplit));
        Assert.Throws<ArgumentException>(() => new SOEvenCharacterCatalog(4, -1).Expression(row.Id, nonsplit));
        Assert.Throws<ArgumentException>(() => new SOEvenCharacterExpression(new(6, 1, [], new(3, 1, "1111")), row));
        Assert.Throws<ArgumentException>(() => new SOEvenCharacterExpression(new(4, -1, [], new(2, -1, "11")), row));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Expression(row.Id, nonsplit, maximumTerms: 0));
        Assert.Empty(catalog.Expression(row.Id, nonsplit, maximumTerms: 1).Terms);
        var hit = new SOEvenJordanClass(4, 1, [new(1, 1, 1), new(1, 1, 1)], orientation: SOOrientation.Even);
        Assert.Throws<InvalidOperationException>(() => catalog.Expression(row.Id, hit, maximumTerms: 1));
    }

    [Fact]
    public void LargeFieldExtensionsUseOnlyTheReducedCyclotomicConductor()
    {
        var catalog = new SOEvenCharacterCatalog(4);
        var row = catalog.Characters(limit: 64).Items.First(r => r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var label = new SOEvenJordanClass(4, 1, [new(1, 1, 1), new(1, 1, 1)], orientation: SOOrientation.Even);
        var f = catalog.Expression(row.Id, label);
        var q = BigInteger.Pow(3, 100);
        var point = new Dictionary<string, Rational> { ["x1"] = new(1, 5), ["x2"] = new(2, 5) };
        var result = f.Specialize(q, point, [1, 2]);
        var z = Cyclotomic.RootOfUnity(5);
        // Even signed permutations give exponents 1+4, 2+2 and their negatives.
        Assert.Equal<Cyclotomic>(2 + z + z.Conjugate(), result.Value);
        Assert.Equal((q + 1) * (q + 1), result.Degree);
    }
}
