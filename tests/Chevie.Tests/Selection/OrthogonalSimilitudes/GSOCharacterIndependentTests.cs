using System.Numerics;

namespace Chevie.Tests;

public class GSOCharacterIndependentTests
{
    [Theory]
    [InlineData(3, 1)]
    [InlineData(5, 1)]
    [InlineData(9, 1)]
    [InlineData(27, 1)]
    [InlineData(3, -1)]
    [InlineData(9, -1)]
    [InlineData(27, -1)]
    public void FourSpaceDegreesAgreeWithIndependentLinearGroupQuotients(int q, int witt)
    {
        // Split GSO4 is (GL2(q) x GL2(q))/common scalars.
        // Nonsplit GSO4 is GL2(q²)/U1 in the Hermitian-matrix model.
        // Enumerate only formal cyclic labels in the four GL2 character families.
        var expected = new Dictionary<BigInteger, BigInteger>();
        if (witt == 1)
        {
            var rows = LinearTwo(q);
            foreach (var a in rows)
                foreach (var b in rows)
                    if ((a.Key.Weight + b.Key.Weight) % (q - 1) == 0)
                        Add(a.Key.Degree * b.Key.Degree, a.Value * b.Value);
        }
        else foreach (var row in LinearTwo(q * q))
                if (row.Key.Weight % (q + 1) == 0) Add(row.Key.Degree, row.Value);
        var catalog = OrdinaryCharacterSelector.GSOEven(2, witt, q % 4);
        var actual = catalog.Characters(limit: 1000).Items
            .GroupBy(r => r.Degree.Evaluate(q).Numerator)
            .ToDictionary(g => g.Key, g => g.Aggregate(BigInteger.Zero, (sum, r) => sum + catalog.Multiplicity(r.Id, q)));
        actual = actual.Where(p => p.Value > 0).ToDictionary();
        Assert.Equal(expected.OrderBy(p => p.Key), actual.OrderBy(p => p.Key));
        Assert.Equal(catalog.GroupOrder.Evaluate(q).Numerator,
            expected.Aggregate(BigInteger.Zero, (sum, p) => sum + p.Key * p.Key * p.Value));
        Assert.Equal(catalog.ClassCount(q), expected.Values.Aggregate(BigInteger.Zero, (a, b) => a + b));
        void Add(BigInteger degree, BigInteger count) => expected[degree] = expected.GetValueOrDefault(degree) + count;
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void CliffordPairRestrictsToBothOrderedSOConstituents(int witt)
    {
        var catalog = OrdinaryCharacterSelector.GSOEven(2, witt, 3);
        var row = catalog.Characters(limit: 1000).Items.Single(r => r.Extension == GSOExtension.Induced &&
            r.Orthogonal.Positive?.Rank == 1 && r.Orthogonal.Positive.WittSign == 1 && r.Orthogonal.Negative?.Rank == 1);
        Assert.Equal(new int?[] { 0, 1 }, row.Restriction.Select(r => r.Constituent));
        Assert.Equal(2, row.TwistStabilizer);
        Assert.Equal(OrthogonalGraphAction.Invariant, row.GraphAction);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(witt == 1 ? (q + 1).Pow(2) : q.Pow(2) + 1, row.Degree);
        Assert.Equal(row.Restriction[0].Degree * 2, row.Degree);
        Assert.Equal((q - 1) * new Rational(1, 2), row.Inputs.Single().Modulus);
        Assert.Equal(q - 1, row.Coordinates.Single().Modulus);
    }

    [Fact]
    public void VeryEvenEmbeddingsAndMultiplierGraphLiftsRemainSeparate()
    {
        var catalog = OrdinaryCharacterSelector.GSOEven(2, 1, 3);
        var rows = catalog.Characters(limit: 1000).Items;
        var axes = rows.Where(r => r.Orthogonal.Positive?.Rank == 2 && r.Orthogonal.Positive.IsDegenerate &&
            r.Orthogonal.Negative == null).ToArray();
        Assert.Equal(4, axes.Length);
        Assert.Equal(new[] { SOOrientation.Even, SOOrientation.Even, SOOrientation.Odd, SOOrientation.Odd },
            axes.Select(r => r.Orthogonal.Orientation!.Value));
        Assert.Equal(new[] { GSOExtension.Marked, GSOExtension.QuadraticTwist, GSOExtension.Marked, GSOExtension.QuadraticTwist },
            axes.Select(r => r.Extension));
        Assert.All(axes, r => { Assert.Equal(OrthogonalGraphAction.Orientation, r.GraphAction); Assert.Equal(LaurentPolynomial.Variable, r.Degree); });
        var negative = rows.Where(r => r.Orthogonal.Positive == null && r.Orthogonal.Negative?.Rank == 2 && r.Degree == LaurentPolynomial.One).ToArray();
        Assert.Equal(2, negative.Length);
        Assert.All(negative, r => Assert.Equal(OrthogonalGraphAction.Multiplier, r.GraphAction));
        Assert.NotEqual(negative[0].Id, negative[1].Id);
        var trivial = rows.Where(r => r.Orthogonal.Negative == null && r.Degree == LaurentPolynomial.One).ToArray();
        Assert.Equal(2, trivial.Length);
        Assert.All(trivial, r => Assert.Equal(OrthogonalGraphAction.Invariant, r.GraphAction));
    }

    [Fact]
    public void UnitaryGeneratorsAndOriginalMarksRetainTheMultiplierRelation()
    {
        var catalog = OrdinaryCharacterSelector.GSOEven(3, 1, 3);
        var row = catalog.Characters(limit: 1000).Items.First(r => r.Orbits.Count == 1 && r.Orbits[0].Sign == -1 &&
            r.Orbits[0].Partition.SequenceEqual(new[] { 2 }) && r.Orthogonal.Positive?.Rank == 1);
        Assert.Equal(new int?[] { 2 }, row.MultiplierPowers);
        Assert.Equal(2, row.Coordinates[0].MultiplierPower);
        Assert.Equal(LaurentPolynomial.Variable + 1, row.Coordinates[0].Modulus);
        Assert.Equal((LaurentPolynomial.Variable - 1) * new Rational(1, 2), row.Inputs[^1].Modulus);
        var original = new BigInteger[] { 1, 0 };
        var point = catalog.Representative(row.Id, 27, original);
        original[0] = 0;
        Assert.Equal(new BigInteger[] { 1, 0 }, point.Exponents);
        var shifted = catalog.Representative(row.Id, 27, [29, -1]);
        Assert.Equal(new BigInteger[] { 29, -1 }, shifted.Exponents);
        Assert.Equal(point.Degree, shifted.Degree);
        var replay = OrdinaryCharacterSelector.GSOEven(3, 1, 3).Representative(shifted);
        Assert.Equal(shifted.Exponents, replay.Exponents);
        Assert.Throws<NotSupportedException>(() => ((IList<BigInteger>)point.Exponents)[0] = 3);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)row.Orbits[0].Partition)[0] = 3);
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 27, [0, 0]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 27, [14, 0]));
        Assert.Throws<ArgumentException>(() => catalog.ValidateParameters(row.Id, 27, [1]));
    }

    [Fact]
    public void FieldCountsAndMarkedBoundsAreSeparateAndIdsKeepTheirScope()
    {
        var catalog = OrdinaryCharacterSelector.GSOEven(2, 1, 3);
        var row = catalog.Characters(limit: 1).Items.Single();
        var prime = (BigInteger.One << 61) - 1;
        Assert.True(catalog.CharacterCount(prime) > long.MaxValue);
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Representative(row.Id, prime, [1, 2, 0]));
        var huge = BigInteger.Pow(3, 101);
        var point = catalog.Representative(row.Id, huge, [1, 2, -3]);
        Assert.Equal(new BigInteger[] { 1, 2, -3 }, point.Exponents);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSOEven(2, -1, 3).Representative(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSOEven(2, 1, 1).Character(row.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSOEven(3, 1, 3).Character(row.Id));
        Assert.Throws<ArgumentException>(() => catalog.Character(row.Id + "x"));
        Assert.Throws<ArgumentException>(() => catalog.Character(catalog.Classes(limit: 1).Items[0].Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Characters(-1));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Characters(limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.CharacterCount(9));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.CharacterCount(15));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSOCharacterCatalog(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSOCharacterCatalog(4, wittSign: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.GSOEven(2, qMod4: 2));
        Assert.Single(OrdinaryCharacterSelector.GSOEven(100).Characters(limit: 1).Items);
    }

    private static Dictionary<(int Degree, int Weight), BigInteger> LinearTwo(int field)
    {
        var rows = new Dictionary<(int, int), BigInteger>();
        var period = field - 1;
        for (var a = 0; a < period; a++) { Add(1, 2 * a); Add(field, 2 * a); }
        for (var a = 0; a < period; a++)
            for (var b = a + 1; b < period; b++) Add(field + 1, a + b);
        var full = field * field - 1;
        for (var c = 0; c < full; c++)
        {
            var frobenius = c * field % full;
            if (c < frobenius) Add(field - 1, c);
        }
        return rows;
        void Add(int degree, int weight)
        {
            var key = (degree, weight % period);
            rows[key] = rows.GetValueOrDefault(key) + 1;
        }
    }
}
