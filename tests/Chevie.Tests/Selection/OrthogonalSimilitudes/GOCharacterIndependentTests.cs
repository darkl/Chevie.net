using System.Numerics;

namespace Chevie.Tests;

public class GOCharacterIndependentTests
{
    [Theory]
    [InlineData(3, 1)]
    [InlineData(5, 1)]
    [InlineData(9, 1)]
    [InlineData(27, 1)]
    [InlineData(3, -1)]
    [InlineData(5, -1)]
    [InlineData(9, -1)]
    public void FourSpaceDegreesMatchIndependentLinearGroupCliffordInventories(int q, int witt)
    {
        var expected = witt == 1 ? LinearTwoCliffordModel.Split(q) : LinearTwoCliffordModel.Nonsplit(q);
        var catalog = OrdinaryCharacterSelector.GOEven(2, witt, q % 4);
        var actual = new Dictionary<BigInteger, BigInteger>();
        foreach (var row in catalog.Characters(limit: 1000).Items)
        {
            var count = catalog.Multiplicity(row.Id, q);
            if (count == 0) continue;
            var degree = row.Degree.Evaluate(q);
            Assert.True(degree.IsInteger); Assert.True(degree.Numerator.Sign > 0);
            actual[degree.Numerator] = actual.GetValueOrDefault(degree.Numerator) + count;
        }
        Assert.Equal(expected.OrderBy(p => p.Key), actual.OrderBy(p => p.Key));
        Assert.Equal(catalog.GroupOrder.Evaluate(q).Numerator,
            expected.Aggregate(BigInteger.Zero, (sum, e) => sum + e.Key * e.Key * e.Value));
        Assert.Equal(catalog.ClassCount(q), expected.Values.Aggregate(BigInteger.Zero, (a, b) => a + b));
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void QuotientCharactersRetainBothIndependentExtensionSigns(int witt)
    {
        // Over the trivial SO row, multiplier parity and relative determinant
        // give the four characters of the C2 x C2 quotient at q=3.
        var catalog = OrdinaryCharacterSelector.GOEven(2, witt, 3);
        var rows = catalog.Characters(limit: 1000).Items.Where(r =>
            r.Orthogonal.Positive?.Rank == 2 && r.Orthogonal.Negative == null && r.Degree == LaurentPolynomial.One).ToArray();
        Assert.Equal(new[] {
            (GSOExtension.Marked, GOExtension.Positive), (GSOExtension.Marked, GOExtension.Negative),
            (GSOExtension.QuadraticTwist, GOExtension.Positive), (GSOExtension.QuadraticTwist, GOExtension.Negative)
        }, rows.Select(r => (r.Connected.Extension, r.Extension)));
        Assert.All(rows, r =>
        {
            Assert.Equal(OrthogonalGraphAction.Invariant, r.GraphAction);
            Assert.Equal(1, r.GraphOrbitSize); Assert.Equal(1, r.DeterminantTwistStabilizer);
            Assert.Single(r.OrthogonalRestriction);
            Assert.Equal(BigInteger.One, catalog.Representative(r.Id, 3, [0]).Degree);
        });
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void MultiplierInductionRetainsTwoEqualSORestrictionsRatherThanTwoDistinctSORows(int witt)
    {
        var catalog = OrdinaryCharacterSelector.GOEven(2, witt, 3);
        var row = catalog.Characters(limit: 1000).Items.Single(r =>
            r.Orthogonal.Positive == null && r.Orthogonal.Negative?.Rank == 2 && r.Degree == (LaurentPolynomial)2);
        Assert.Equal(GOExtension.Induced, row.Extension);
        Assert.Equal(OrthogonalGraphAction.Multiplier, row.GraphAction);
        Assert.Equal(new[] { GSOExtension.Marked, GSOExtension.QuadraticTwist }, row.Restriction.Select(g => g.Extension));
        Assert.NotEqual(row.Restriction[0].Id, row.Restriction[1].Id);
        Assert.Equal(2, row.OrthogonalRestriction.Count);
        Assert.Equal(row.OrthogonalRestriction[0].Id, row.OrthogonalRestriction[1].Id);
        Assert.Equal(2, row.DeterminantTwistStabilizer);
        Assert.All(row.OrthogonalRestriction, so => Assert.Equal(LaurentPolynomial.One, so.Degree));
    }

    [Fact]
    public void VeryEvenEmbeddingsInduceInPairsWithTheOriginalMultiplierLift()
    {
        var rows = OrdinaryCharacterSelector.GOEven(2, 1, 3).Characters(limit: 1000).Items.Where(r =>
            r.Orthogonal.Positive is { Rank: 2, IsDegenerate: true } && r.Orthogonal.Negative == null).ToArray();
        Assert.Equal(2, rows.Length);
        Assert.Equal(new[] { GSOExtension.Marked, GSOExtension.QuadraticTwist }, rows.Select(r => r.Connected.Extension));
        foreach (var row in rows)
        {
            Assert.Equal(GOExtension.Induced, row.Extension);
            Assert.Equal(OrthogonalGraphAction.Orientation, row.GraphAction);
            Assert.Equal(2 * LaurentPolynomial.Variable, row.Degree);
            Assert.Equal(new SOOrientation?[] { SOOrientation.Even, SOOrientation.Odd },
                row.OrthogonalRestriction.Select(so => so.Orientation));
            Assert.NotEqual(row.OrthogonalRestriction[0].Id, row.OrthogonalRestriction[1].Id);
            Assert.All(row.Restriction, g => Assert.Equal(row.Connected.Extension, g.Extension));
        }
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void OuterExtensionsOfAnInducedGSORowKeepBothOrderedSOConstituents(int witt)
    {
        var rows = OrdinaryCharacterSelector.GOEven(2, witt, 3).Characters(limit: 1000).Items.Where(r =>
            r.Connected.Extension == GSOExtension.Induced &&
            r.Orthogonal.Positive is { Rank: 1, WittSign: 1 } && r.Orthogonal.Negative?.Rank == 1).ToArray();
        Assert.Equal(new[] { GOExtension.Positive, GOExtension.Negative }, rows.Select(r => r.Extension));
        foreach (var row in rows)
        {
            Assert.Equal(OrthogonalGraphAction.Invariant, row.GraphAction);
            Assert.Single(row.Restriction);
            Assert.Equal(new int?[] { 0, 1 }, row.OrthogonalRestriction.Select(so => so.Constituent));
            var q = LaurentPolynomial.Variable;
            Assert.Equal(witt == 1 ? (q + 1).Pow(2) : q.Pow(2) + 1, row.Degree);
        }
    }

    [Fact]
    public void UnreducedUnitaryCoordinatesAndImmutableReplayKeepAllNativeScopeMarks()
    {
        var catalog = OrdinaryCharacterSelector.GOEven(3, 1, 3);
        var row = catalog.Characters(limit: 1000).Items.First(r =>
            r.Extension == GOExtension.Positive && r.Connected.Extension == GSOExtension.Marked &&
            r.Orbits.Count == 1 && r.Orbits[0].Sign == -1 && r.Orbits[0].Partition.SequenceEqual(new[] { 2 }) &&
            r.Orthogonal.Positive?.Rank == 1);
        Assert.Equal(2, row.Coordinates[0].MultiplierPower);
        Assert.Equal(LaurentPolynomial.Variable + 1, row.Coordinates[0].Modulus);
        Assert.Equal(LaurentPolynomial.Variable - 1, row.Coordinates[^1].Modulus);
        var digits = new BigInteger[] { 29, -1 };
        var point = catalog.Representative(row.Id, 27, digits);
        digits[0] = 0;
        Assert.Equal(new BigInteger[] { 29, -1 }, point.Exponents);
        Assert.Equal(point.Degree, OrdinaryCharacterSelector.GOEven(3, 1, 3).Representative(point).Degree);
        Assert.Throws<NotSupportedException>(() => ((IList<BigInteger>)point.Exponents)[0] = 0);
        Assert.Throws<NotSupportedException>(() => ((IList<GSOCharacterFamily>)row.Restriction).Clear());
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 27, [0, 0]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 27, [14, 0]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 27, [1]));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GOEven(3, -1, 3).Representative(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GOEven(3, 1, 1).Representative(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GOEven(2, 1, 3).Representative(point));
        Assert.Throws<ArgumentException>(() => catalog.Character(row.Connected.Id));
        Assert.Throws<ArgumentException>(() => catalog.Character(row.Id + "x"));
        Assert.Throws<ArgumentException>(() => catalog.Character(catalog.Classes(limit: 1).Items[0].Id));
    }

    [Fact]
    public void FieldCapacitiesRemainArbitraryPrecisionAndThePlaneSelectorIsExplicit()
    {
        var catalog = OrdinaryCharacterSelector.GOEven(2, 1, 3);
        var prime = (BigInteger.One << 61) - 1;
        Assert.True(catalog.Admits(prime));
        Assert.True(catalog.CharacterCount(prime) > long.MaxValue);
        Assert.Equal(catalog.ClassCount(prime), catalog.CharacterCount(prime));
        var row = catalog.Characters(limit: 1).Items.Single();
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Representative(row.Id, prime, [1, 2, 0]));
        var huge = BigInteger.Pow(3, 101);
        var point = catalog.Representative(row.Id, huge, [1, 2, -3]);
        Assert.Equal(new BigInteger[] { 1, 2, -3 }, point.Exponents);
        Assert.Single(OrdinaryCharacterSelector.GOEven(100).Characters(limit: 1).Items);
        Assert.False(catalog.Admits(9)); Assert.False(catalog.Admits(4));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.CharacterCount(15));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.CharacterCount(9));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Characters(-1));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Characters(limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.GOEven(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOCharacterCatalog(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOCharacterCatalog(4, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOCharacterCatalog(4, qMod4: 2));
    }
}
