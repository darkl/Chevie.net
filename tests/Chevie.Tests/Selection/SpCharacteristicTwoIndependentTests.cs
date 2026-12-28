using System.Numerics;

namespace Chevie.Tests;

public class SpCharacteristicTwoIndependentTests
{
    [Theory]
    [InlineData(2, new[] { 1, 1, 2 }, new[] { 1, 2, 3 })]
    [InlineData(4, new[] { 1, 3, 3, 4, 5 }, new[] { 1, 12, 12, 15, 20 })]
    [InlineData(8, new[] { 1, 7, 7, 7, 7, 8, 9, 9, 9 }, new[] { 1, 56, 56, 56, 56, 63, 72, 72, 72 })]
    public void RankOneMatchesSL2OverEvenFieldsIncludingS3AndA5(int q, int[] degrees, int[] sizes)
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(1);
        Assert.Equal(q + 1, selector.ClassCount(q));
        Assert.Equal(q + 1, selector.CharacterCount(q));
        var actualDegrees = selector.Characters(limit: 100).Items.SelectMany(r =>
            Enumerable.Repeat((int)r.Degree.Evaluate(q).Numerator, (int)selector.Multiplicity(r.Id, q))).Order();
        var actualSizes = selector.Classes(limit: 100).Items.SelectMany(c =>
            Enumerable.Repeat((int)c.ClassSize.Evaluate(q).Numerator, (int)selector.Multiplicity(c.Id, q))).Order();
        Assert.Equal(degrees, actualDegrees);
        Assert.Equal(sizes, actualSizes);
        Assert.Equal(q * (q * q - 1), selector.GroupOrder.Evaluate(q).Numerator);
    }

    [Fact]
    public void RankTwoAtTwoMatchesS6AndSymbolicMassesAgree()
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(2);
        var rows = selector.Characters(limit: 1000).Items;
        var columns = selector.Classes(limit: 1000).Items;
        Assert.Equal(new[] { 1, 1, 5, 5, 5, 5, 9, 9, 10, 10, 16 }, rows.SelectMany(r =>
            Enumerable.Repeat((int)r.Degree.Evaluate(2).Numerator, (int)selector.Multiplicity(r.Id, 2))).Order());
        Assert.Equal(new[] { 1, 15, 15, 40, 40, 45, 90, 90, 120, 120, 144 }, columns.SelectMany(c =>
            Enumerable.Repeat((int)c.ClassSize.Evaluate(2).Numerator, (int)selector.Multiplicity(c.Id, 2))).Order());
        Assert.Equal(selector.GroupOrder, rows.Aggregate(LaurentPolynomial.Zero, (sum, r) => sum + r.Multiplicity * r.Degree.Pow(2)));
        Assert.Equal(selector.GroupOrder, columns.Aggregate(LaurentPolynomial.Zero, (sum, c) => sum + c.Multiplicity * c.ClassSize));
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q.Pow(2) + 2 * q + 3, rows.Aggregate(LaurentPolynomial.Zero, (sum, r) => sum + r.Multiplicity));
        Assert.Equal(q.Pow(2) + 2 * q + 3, columns.Aggregate(LaurentPolynomial.Zero, (sum, c) => sum + c.Multiplicity));
    }

    [Fact]
    public void EpsilonMarksAndRationalComponentsAreDifferentKindsOfData()
    {
        var catalog = new SpCharacteristicTwoClassCatalog(4);
        var epsilonOne = catalog.ClassInfo([], new(2, "22"));
        var epsilonZero = catalog.ClassInfo([], new(2, "(22)"));
        Assert.Equal(epsilonOne.SelfDual!.Partition, epsilonZero.SelfDual!.Partition);
        Assert.Empty(epsilonOne.SelfDual.EpsilonZeroParts);
        Assert.Equal(new[] { 2 }, epsilonZero.SelfDual.EpsilonZeroParts);
        Assert.NotEqual(epsilonOne.SelfDual.GeometricClassIndex, epsilonZero.SelfDual.GeometricClassIndex);
        Assert.NotEqual(epsilonOne.TypeName, epsilonZero.TypeName);
        var first = catalog.ClassInfo([], new(2, "4(11)"));
        var second = catalog.ClassInfo([], new(2, "4(2)"));
        Assert.Equal(first.SelfDual!.GeometricClassIndex, second.SelfDual!.GeometricClassIndex);
        Assert.NotEqual(first.SelfDual.ComponentRepresentative, second.SelfDual.ComponentRepresentative);
        Assert.Equal(first.CentralizerOrder, second.CentralizerOrder);
        Assert.Equal(2 * LaurentPolynomial.Variable.Pow(2), first.CentralizerOrder);
        Assert.Equal(first.SelfDual.UnipotentLabel, first.SelfDual.SimilitudePartner);
        Assert.Equal(second.SelfDual.UnipotentLabel, second.SelfDual.SimilitudePartner);
        Assert.Equal(new Rational(30600), first.ClassSize.Evaluate(4));
        Assert.Throws<ArgumentException>(() => new SpCharacteristicTwoBlock(1, "2(2)"));
        Assert.Throws<ArgumentException>(() => new SpSelfDualBlock(1, 2, "(22)"));
    }

    [Fact]
    public void PrimitiveTracePoolsUseTheCharacteristicTwoArtinSchreierCounts()
    {
        var catalog = new SpCharacteristicTwoClassCatalog(4);
        var q = LaurentPolynomial.Variable;
        Assert.Equal((q - 2) * new Rational(1, 2), catalog.OrbitCount(1, 1));
        Assert.Equal(q * new Rational(1, 2), catalog.OrbitCount(1, -1));
        Assert.Equal(q * (q - 2) * new Rational(1, 4), catalog.OrbitCount(2, 1));
        Assert.Equal(q.Pow(2) * new Rational(1, 4), catalog.OrbitCount(2, -1));
        var repeated = catalog.ClassInfo([new(1, 1, 1), new(1, 1, 1)]);
        Assert.Equal((q - 2) * (q - 4) * new Rational(1, 8), repeated.ClassMultiplicity);
        Assert.Equal(BigInteger.Zero, repeated.Multiplicity(2));
        Assert.Equal(BigInteger.Zero, repeated.Multiplicity(4));
        Assert.Equal(new BigInteger(3), repeated.Multiplicity(8));
        var coloured = new SpCharacteristicTwoClassCatalog(12).ClassInfo([
            new(1, -1, 2), new(1, -1, 1, 1), new(1, -1, 2)]);
        Assert.Equal(q * (q - 2) * (q - 4) * new Rational(1, 16), coloured.ClassMultiplicity);
        Assert.Equal(new BigInteger(12), coloured.Multiplicity(8));
    }

    [Fact]
    public void FieldAndOrbitGuardsDoNotImposeOddCharacteristicParity()
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Sign: 1 }]);
        selector.ValidateParameters(row.Id, 4, [1]);
        selector.ValidateParameters(row.Id, 4, [2]);
        Assert.Throws<ArgumentException>(() => selector.ValidateParameters(row.Id, 4, [0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ValidateParameters(row.Id, 3, [1]));
        var split = selector.ClassCatalog.ClassInfo([new(1, 1, 1)]);
        split.ValidateOrbits(4, [new(1, 3)]);
        Assert.Throws<ArgumentException>(() => split.ValidateOrbits(4, [new(1, 5)]));
        Assert.Throws<ArgumentException>(() => split.ValidateOrbits(4, [new(1, 2)]));
        var repeated = new SpCharacteristicTwoClassCatalog(4).ClassInfo([new(1, 1, 1), new(1, 1, 1)]);
        Assert.Throws<ArgumentException>(() => repeated.ValidateOrbits(8, [new(1, 7), new(6, 7)]));
        Assert.False(selector.Admits(9));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ClassCount(9));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ClassCount(6));
        Assert.Throws<ArgumentException>(() => selector.Character(OrdinaryCharacterSelector.Sp(1).Characters(limit: 1).Items[0].Id));
        Assert.Throws<ArgumentException>(() => selector.Class(selector.Classes(limit: 1).Items[0].Id + "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Classes(limit: 0));
    }

    [Fact]
    public void LargeFieldsAndHighRankPrefixesRequireNoValueExpansion()
    {
        var q = BigInteger.Pow(2, 100);
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(2);
        Assert.Equal(q * q + 2 * q + 3, selector.ClassCount(q));
        Assert.Equal(selector.ClassCount(q), selector.CharacterCount(q));
        var rankOne = OrdinaryCharacterSelector.SpCharacteristicTwo(1);
        var row = rankOne.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Sign: 1 }]);
        rankOne.ValidateParameters(row.Id, q, [BigInteger.One]);
        rankOne.ClassCatalog.ClassInfo([new(1, 1, 1)]).ValidateOrbits(q, [new Rational(1, q - 1)]);
        var high = OrdinaryCharacterSelector.SpCharacteristicTwo(20);
        Assert.Equal(1, high.Characters(limit: 1).NextOffset);
        Assert.Equal(1, high.Classes(limit: 1).NextOffset);
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpCharacteristicTwoClassCatalog(3));
        Assert.Throws<ArgumentException>(() => new SpCharacteristicTwoJordanClass(4, [new(1, 1, 1)]));
    }
}
