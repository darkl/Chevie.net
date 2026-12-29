using System.Numerics;

namespace Chevie.Tests;

public class GOValueIndependentTests
{
    [Theory]
    [InlineData(3, 1)]
    [InlineData(5, 1)]
    [InlineData(9, 1)]
    [InlineData(3, -1)]
    [InlineData(5, -1)]
    [InlineData(9, -1)]
    public void SteinbergExtensionOnAReflectionHasTheOddCentralizerDegreeAndVanishesOnUnipotentParts(int q, int witt)
    {
        // Split: tensor interchange on St(GL2) x St(GL2) has trace q.
        // Nonsplit: the Frobenius extension of St(GL2(q²)) has trace q.
        // The negative outer extension is the relative determinant twist.
        var catalog = OrdinaryCharacterSelector.GOEven(2, witt, q % 4);
        var rows = catalog.Characters(limit: 1000).Items.Where(r =>
            r.Connected.Extension == GSOExtension.Marked && r.Orthogonal.Positive?.Rank == 2 &&
            r.Orthogonal.Negative == null && r.Degree == LaurentPolynomial.Variable.Pow(2)).ToArray();
        Assert.Equal(2, rows.Length);
        var classes = catalog.ClassCatalog(determinantSign: -1);
        foreach (var row in rows)
        {
            var reflection = classes.ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"));
            var expression = catalog.Expression(row.Id, reflection);
            Assert.Equal((int)row.Extension * LaurentPolynomial.Variable, Assert.Single(expression.Terms).Coefficient);
            Assert.Equal<Cyclotomic>((int)row.Extension * q, expression.Specialize(q, Square(), [0]).Value);
            var nonsemisimple = classes.ClassInfo([], new SOOddBlock(1, "2"), new SOOddBlock(0, "1"));
            Assert.Equal(Cyclotomic.Zero, catalog.Expression(row.Id, nonsemisimple).Specialize(q, Square(), [0]).Value);
        }
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void QuotientCharactersSeparateMultiplierParityDeterminantAndArbitraryScalarTwists(int witt)
    {
        // GO/GSO has character nu = det/mu^n. The connected quadratic
        // multiplier lift is independent of nu, and omega is a full C8 residue.
        const int q = 9;
        var catalog = OrdinaryCharacterSelector.GOEven(2, witt, 1);
        var rows = catalog.Characters(limit: 1000).Items.Where(r =>
            r.Orthogonal.Positive?.Rank == 2 && r.Orthogonal.Negative == null &&
            r.Degree == LaurentPolynomial.One).ToArray();
        Assert.Equal(4, rows.Length);
        var square = catalog.ClassCatalog().ClassInfo([], new SOEvenBlock(2, witt, "11,11"), null);
        var squareOuter = catalog.ClassCatalog(determinantSign: -1)
            .ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"));
        var nonsquare = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare)
            .ClassInfo([new SpPrimary(2, witt, 1)]);
        var nonsquareOuter = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1)
            .ClassInfo([new SpPrimary(1, 1, 1)], new SOOddBlock(0, "1"));
        foreach (var label in new[] { square, squareOuter, nonsquare, nonsquareOuter })
        {
            var ns = label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Nonsquare;
            var values = ns ? Nonsquare(q) : Square();
            if (label.Primary.Count != 0)
                values["x1"] = label.Primary[0].Degree == 1 ? Rational.Zero : label.Primary[0].Sign == 1 ?
                    new Rational(2, q * q - 1) : new Rational(1, (q - 1) * (q * q + 1));
            foreach (var row in rows)
                foreach (var omega in new[] { 0, 1, -1, 9 })
                {
                    var expected = ns ? Cyclotomic.RootOfUnity(8).Pow(omega) : Cyclotomic.One;
                    if (ns && row.Connected.Extension == GSOExtension.QuadraticTwist) expected = -expected;
                    if (label.DeterminantSign == -1 && row.Extension == GOExtension.Negative) expected = -expected;
                    var expression = catalog.Expression(row.Id, label);
                    Assert.Equal(expected, expression.Specialize(q, values, [omega]).Value);
                }
        }
    }

    [Fact]
    public void InducedOuterZeroChecksBothFullMarkedDomainsAndReplayScope()
    {
        var catalog = OrdinaryCharacterSelector.GOEven(2, 1, 1);
        var row = catalog.Characters(limit: 1000).Items.First(r =>
            r.Extension == GOExtension.Induced && r.Orbits.Count == 2 && r.Orbits.All(o => o.Degree == 1 && o.Sign == 1));
        var classes = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1);
        var label = classes.ClassInfo([new SpPrimary(1, 1, 1)], new SOOddBlock(0, "1"));
        var expression = catalog.Expression(row.Id, label);
        var values = Nonsquare(9); values["x1"] = Rational.Zero;
        Assert.Empty(expression.Terms);
        Assert.Equal(Cyclotomic.Zero, expression.Specialize(9, values, [1, 2, 0]).Value);
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, values, [0, 2, 0]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, values, [1, 7, 0]));
        var wrong = new Dictionary<string, Rational>(values) { ["c"] = Rational.Zero };
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, wrong, [1, 2, 0]));
        wrong = new(values) { ["x1"] = new Rational(1, 16) };
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, wrong, [1, 2, 0]));
        Assert.Throws<ArgumentException>(() => catalog.Expression(row.Id,
            new GOClassCatalog(4, -1, MultiplierSquareClass.Nonsquare).ClassInfo([new SpPrimary(1, 1, 1)], new SOOddBlock(0, "1"))));
    }

    [Fact]
    public void BothForkEmbeddingsInduceTheSameFullGOClassValueAndLargeFieldsRemainExact()
    {
        var catalog = OrdinaryCharacterSelector.GOEven(2, 1, 1);
        var row = catalog.Characters(limit: 1000).Items.First(r =>
            r.GraphAction == OrthogonalGraphAction.Orientation && r.Orthogonal.Positive?.Rank == 2 &&
            r.Connected.Extension == GSOExtension.Marked);
        var classes = catalog.ClassCatalog();
        var even = classes.ClassInfo(new SOEvenJordanClass(4, 1, [], new SOEvenBlock(2, 1, "11,2")));
        var odd = classes.ClassInfo(new SOEvenJordanClass(4, 1, [], new SOEvenBlock(2, 1, "2,11"), orientation: SOOrientation.Odd));
        Assert.Equal(even.TypeName, odd.TypeName);
        Assert.Equal(catalog.Expression(row.Id, even).Specialize(9, Square(), [0]).Value,
            catalog.Expression(row.Id, odd).Specialize(9, Square(), [0]).Value);
        var steinberg = catalog.Characters(limit: 1000).Items.Single(r => r.Extension == GOExtension.Positive &&
            r.Connected.Extension == GSOExtension.Marked && r.Orthogonal.Positive?.Rank == 2 && r.Orthogonal.Negative == null &&
            r.Degree == LaurentPolynomial.Variable.Pow(2));
        var reflection = catalog.ClassCatalog(determinantSign: -1).ClassInfo([], new SOOddBlock(1, "11"), new SOOddBlock(0, "1"));
        var huge = BigInteger.Pow(3, 100);
        var exact = catalog.Expression(steinberg.Id, reflection).Specialize(huge, Square(), [0]);
        Assert.Equal(huge * huge, exact.Degree); Assert.Equal(new Cyclotomic(1, [new Rational(huge)]), exact.Value);
    }

    [Theory]
    [InlineData(9, 1)]
    [InlineData(9, -1)]
    [InlineData(27, 1)]
    [InlineData(27, -1)]
    public void UnitaryDeterminantsRetainTheirCoupledMultiplierRelationOnAnImproperClass(int q, int witt)
    {
        var catalog = OrdinaryCharacterSelector.GOEven(3, witt, q % 4);
        var row = catalog.Characters(limit: 10_000).Items.First(r => r.Extension == GOExtension.Positive &&
            r.Connected.Extension == GSOExtension.Marked && r.Orthogonal.Positive?.Rank == 1 &&
            r.Orthogonal.Negative == null && r.Orbits is [{ Degree: 1, Sign: -1 }] &&
            r.Orbits[0].Partition.SequenceEqual(new[] { 1, 1 }));
        var label = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1)
            .ClassInfo([], new SOOddBlock(1, "11"), scalarOrder: 2);
        var expression = catalog.Expression(row.Id, label);
        var values = Nonsquare(q);
        var value = expression.Specialize(q, values, [1, 0]).Value;
        Assert.NotEqual(Cyclotomic.Zero, value);
        Assert.Equal(2, row.Coordinates[0].MultiplierPower);
        // eta^(q+1) = omega², with the original eta and omega starts retained.
        Assert.Equal(value, expression.Specialize(q, values, [q + 2, -2]).Value);
        Assert.NotEqual(value, expression.Specialize(q, values, [q + 2, -1]).Value);
    }

    [Theory]
    [InlineData(9, 1)]
    [InlineData(9, -1)]
    [InlineData(27, 1)]
    [InlineData(27, -1)]
    public void RankFourForksGiveTheIndependentMaximalIsotropicPlaneInductions(int q, int witt)
    {
        // Over K=F_(q²), SO5 has (Q+1)(Q²+1) maximal isotropic planes.
        // The inducing GL2 trivial and Steinberg rows have degrees 1 and Q.
        // A regular return fixes one such plane with regular GL2 unipotence.
        var catalog = OrdinaryCharacterSelector.GOEven(5, witt, q % 4);
        var rows = catalog.Characters(limit: 100_000).Items;
        var classes = catalog.ClassCatalog(MultiplierSquareClass.Nonsquare, determinantSign: -1);
        var identity = classes.ClassInfo([], new SOOddBlock(2, "11111"), scalarOrder: 2);
        var regular = classes.ClassInfo([], new SOOddBlock(2, "5"), scalarOrder: 2);
        var Q = LaurentPolynomial.Variable.Pow(2);
        // The native catalog keeps fork indices 7 and 0. Their connected
        // quadratic twists reverse the nonsquare trace independently.
        foreach (var (index, steinberg) in new[] { (7, false), (0, true) })
            foreach (var lift in new[] { GSOExtension.Marked, GSOExtension.QuadraticTwist })
            {
                var row = rows.Single(r => r.Extension == GOExtension.Positive && r.Connected.Extension == lift &&
                    r.Orthogonal.Positive?.Rank == 1 && r.Orthogonal.Negative is { Rank: 4 } core && core.CharacterIndex == index);
                var sign = -(int)lift;
                var degree = sign * (Q + 1) * (Q.Pow(2) + 1) * (steinberg ? Q : LaurentPolynomial.One);
                var expression = catalog.Expression(row.Id, identity);
                Assert.Equal(degree, Assert.Single(expression.Terms).Coefficient);
                Assert.Equal(new Cyclotomic(1, [degree.Evaluate(q)]), expression.Specialize(q, Nonsquare(q), [0]).Value);
                Assert.Equal<Cyclotomic>(steinberg ? 0 : sign,
                    catalog.Expression(row.Id, regular).Specialize(q, Nonsquare(q), [0]).Value);
            }
    }

    private static Dictionary<string, Rational> Square() => new() { ["mu"] = Rational.Zero, ["c"] = Rational.Zero };
    private static Dictionary<string, Rational> Nonsquare(int q) => new() { ["mu"] = new(1, q - 1), ["c"] = new(1, 2 * (q - 1)) };
}
