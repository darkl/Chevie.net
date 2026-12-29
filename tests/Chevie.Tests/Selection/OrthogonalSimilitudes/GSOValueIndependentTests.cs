using System.Numerics;
using System.Reflection;

namespace Chevie.Tests;

public class GSOValueIndependentTests
{
    [Theory]
    [InlineData(SOOrientation.Even)]
    [InlineData(SOOrientation.Odd)]
    public void SplitFourSpaceUsesTheTwoTensorAxesAndTheQuadraticExtension(SOOrientation orientation)
    {
        // GSO4+ = (GL2 x GL2)/common scalars. For eigenvalues c,-c
        // and 1,-1 the two Steinberg factors have values -1 and +1.
        var catalog = OrdinaryCharacterSelector.GSOEven(2, 1, 3);
        var label = new GSOClassCatalog(4, 1, MultiplierSquareClass.Nonsquare, 3)
            .ClassInfo([], new(1, 1, "11"), fullScalarOrder: 2, orientation: orientation);
        var rows = catalog.Characters(limit: 1000).Items.Where(r =>
            r.Orthogonal.Positive?.Rank == 2 && r.Orthogonal.Negative == null).ToArray();
        Assert.Equal(8, rows.Length);
        foreach (var row in rows)
        {
            var core = row.Orthogonal.Positive!;
            var value = core.Degree == LaurentPolynomial.One ? 1 :
                core.Degree == LaurentPolynomial.Variable.Pow(2) ? -1 :
                row.Orthogonal.Orientation == orientation ? 1 : -1;
            var expression = catalog.Expression(row.Id, label);
            var term = Assert.Single(expression.Terms);
            Assert.Equal((LaurentPolynomial)(value * (int)row.Extension), term.Coefficient);
            var argument = Assert.IsType<CharacterArgument.Eigenvalue>(Assert.Single(term.Arguments));
            Assert.Equal("mu", argument.Name);
            Assert.Equal(1, argument.FieldDegree);
            Assert.Empty(term.Powers);
            Assert.Equal<Cyclotomic>(-value * (int)row.Extension,
                expression.Specialize(3, NonsquarePoint(3), [1]).Value);
        }
    }

    [Theory]
    [InlineData(SOOrientation.Even)]
    [InlineData(SOOrientation.Odd)]
    public void NonsplitFourSpaceHasTheEllipticLinearSteinbergValue(SOOrientation orientation)
    {
        // GSO4- = GL2(q²)/U1 on Hermitian matrices. The two eigenvalues
        // b,-b are elliptic over F_(q²), so the Steinberg value is -1.
        var catalog = OrdinaryCharacterSelector.GSOEven(2, -1, 3);
        var row = catalog.Characters(limit: 1000).Items.Single(r =>
            r.Extension == GSOExtension.Marked && r.Orthogonal.Positive?.Rank == 2 &&
            r.Degree == LaurentPolynomial.Variable.Pow(2));
        var label = new GSOClassCatalog(4, -1, MultiplierSquareClass.Nonsquare, 3)
            .ClassInfo([], new(1, -1, "11"), fullScalarOrder: 2, orientation: orientation);
        var expression = catalog.Expression(row.Id, label);
        Assert.Equal(-LaurentPolynomial.One, Assert.Single(expression.Terms).Coefficient);
        Assert.Equal<Cyclotomic>(1, expression.Specialize(3, NonsquarePoint(3), [1]).Value);
    }

    [Theory]
    [InlineData(3, 1)]
    [InlineData(5, 1)]
    [InlineData(7, 1)]
    [InlineData(9, 1)]
    [InlineData(3, -1)]
    [InlineData(5, -1)]
    [InlineData(7, -1)]
    [InlineData(9, -1)]
    public void ExchangedCuspidalSignsFollowTheModTwoUnipotentTrace(int field, int witt)
    {
        // On the underlying 3311 class the mod-two trace fixes the
        // ordered D4 cuspidal sign, including the nonsplit form.
        var catalog = OrdinaryCharacterSelector.GSOEven(4, witt, field % 4);
        var index = CuspidalIndex(witt);
        var row = catalog.Characters(limit: 10_000).Items.Single(r =>
            r.Extension == GSOExtension.Marked && r.Orthogonal.Negative == null &&
            r.Orthogonal.Positive?.Rank == 4 && r.Orthogonal.Positive.CharacterIndex == index);
        var domain = new GSOClassCatalog(8, witt, MultiplierSquareClass.Nonsquare, field % 4);
        var q = LaurentPolynomial.Variable;
        var delta = field % 4 == 1 ? 1 : -1;
        foreach (var (name, mark) in new[] { ("2,2(11)", 1), ("2,2(2)", -1) })
        {
            var expression = catalog.Expression(row.Id, domain.ClassInfo([], new(2, witt, name), fullScalarOrder: 2));
            Assert.Equal(new[] { (LaurentPolynomial)new Rational(-1, 2), q.Pow(2) * new Rational(-witt * mark * delta, 2) },
                expression.Terms.Select(t => t.Coefficient));
            var expected = (-1 - witt * mark * delta * field * field) / 2;
            Assert.Equal<Cyclotomic>(expected, expression.Specialize(field, NonsquarePoint(field), [0]).Value);
            var unipotentValue = delta * mark == witt ? field * field * field : 0;
            Assert.Equal(0, (expected - unipotentValue) % 2);
        }
    }

    [Theory]
    [InlineData(SOOrientation.Even, 3)]
    [InlineData(SOOrientation.Odd, 1)]
    public void UnitaryTwoCycleRetainsItsFrameAndCoupledMultiplierPeriod(SOOrientation orientation, int power)
    {
        var catalog = OrdinaryCharacterSelector.GSOEven(2, -1, 3);
        var row = catalog.Characters(limit: 1000).Items.First(r =>
            r.Extension == GSOExtension.Marked && r.Orthogonal.Orientation == SOOrientation.Even &&
            r.Orthogonal.Factors is [{ Degree: 2, Sign: -1 }]);
        var label = new GSOClassCatalog(4, -1, MultiplierSquareClass.Nonsquare, 3)
            .ClassInfo([new(2, -1, 1)], orientation: orientation);
        var marks = NonsquarePoint(3);
        marks["x1"] = new(1, 20);
        var expected = -(Cyclotomic.RootOfUnity(20).Pow(power) + Cyclotomic.RootOfUnity(20).Pow(10 - power));
        var expression = catalog.Expression(row.Id, label);
        Assert.Equal(expected, expression.Specialize(3, marks, [1, 0]).Value);
        // eta^(q²+1) = omega: the starts must not be reduced independently.
        Assert.Equal(expected, expression.Specialize(3, marks, [11, -1]).Value);
        Assert.NotEqual(expected, expression.Specialize(3, marks, [11, 0]).Value);
    }

    [Theory]
    [InlineData(5, SOOrientation.Even)]
    [InlineData(5, SOOrientation.Odd)]
    [InlineData(7, SOOrientation.Even)]
    [InlineData(7, SOOrientation.Odd)]
    [InlineData(9, SOOrientation.Even)]
    [InlineData(9, SOOrientation.Odd)]
    public void NonuniformNegativeFactorUsesTheComplementSpinorLift(int field, SOOrientation orientation)
    {
        var catalog = OrdinaryCharacterSelector.GSOEven(6, 1, field % 4);
        var cusp = CuspidalIndex(1);
        var row = Find(catalog, r =>
            r.Extension == GSOExtension.Marked && r.Orthogonal.Positive is { Rank: 2, CharacterIndex: 1 } &&
            r.Orthogonal.Negative is { Rank: 4 } negative && negative.CharacterIndex == cusp);
        var label = new GSOClassCatalog(12, 1, MultiplierSquareClass.Nonsquare, field % 4)
            .ClassInfo([new(2, 1, 1)], new(2, 1, "2,2(11)"), orientation: orientation);
        var marks = NonsquarePoint(field);
        marks["x1"] = new(2, field * field - 1);
        var expression = catalog.Expression(row.Id, label);
        var delta = field % 4 == 1 ? 1 : -1;
        var nonuniform = expression.Terms.Where(t => t.Coefficient.Degree == 2).ToArray();
        Assert.Equal(8, nonuniform.Length);
        Assert.Equal(Enumerable.Range(0, 8).Select(i =>
            LaurentPolynomial.Variable.Pow(2) * new Rational((i < 4 ? 1 : -1) * delta, 8)),
            nonuniform.Select(t => t.Coefficient));
        Assert.Equal<Cyclotomic>((orientation == SOOrientation.Even ? -1 : 1) * (1 + delta * field * field),
            expression.Specialize(field, marks, [0]).Value);
    }

    [Fact]
    public void SquareCosetSumsBothCliffordConstituentsAndNonsquareZeroStillValidates()
    {
        var catalog = OrdinaryCharacterSelector.GSOEven(2, 1, 1);
        var row = catalog.Characters(limit: 1000).Items.Single(r =>
            r.Extension == GSOExtension.Induced && r.Orthogonal.Positive is { Rank: 1, WittSign: 1 } && r.Orthogonal.Negative?.Rank == 1);
        var square = new GSOClassCatalog(4).ClassInfo(new SOEvenJordanClass(4, 1, [], new(2, 1, "2,2(11)")));
        var expression = catalog.Expression(row.Id, square);
        Assert.Equal((LaurentPolynomial.Variable + 1).Pow(2), expression.Degree);
        Assert.Equal<Cyclotomic>(-1, expression.Specialize(5, new Dictionary<string, Rational> { ["c"] = new(1, 4), ["mu"] = new(1, 2) }, [0]).Value);
        var nonsquare = new GSOClassCatalog(4, 1, MultiplierSquareClass.Nonsquare)
            .ClassInfo([], new(1, 1, "11"), fullScalarOrder: 2);
        var zero = catalog.Expression(row.Id, nonsquare);
        Assert.Empty(zero.Terms);
        Assert.Equal(Cyclotomic.Zero, zero.Specialize(5, NonsquarePoint(5), [0]).Value);
        Assert.Throws<ArgumentException>(() => zero.Specialize(5, new Dictionary<string, Rational> { ["c"] = 0, ["mu"] = 0 }, [0]));
        Assert.Throws<ArgumentException>(() => zero.Specialize(5, NonsquarePoint(5), []));
        Assert.Throws<ArgumentOutOfRangeException>(() => zero.Specialize(3, NonsquarePoint(3), [0]));
        Assert.Throws<ArgumentException>(() => zero.Specialize(5, new Dictionary<string, Rational> { ["c"] = new(1, 8), ["mu"] = new(1, 4), ["extra"] = 0 }, [0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Expression(row.Id, square, maximumTerms: 0));
        Assert.Throws<InvalidOperationException>(() => catalog.Expression(row.Id, square, maximumTerms: 1));
        Assert.Throws<ArgumentException>(() => catalog.Expression(row.Id, new GSOClassCatalog(4, -1).Classes(limit: 1).Items[0].Class));

    }

    [Theory]
    [InlineData(0, 1)]
    [InlineData(2, -1)]
    [InlineData(4, 1)]
    public void ExchangeRecurrenceMatchesThePinnedHeightFourCalculation(int height, int expected)
    {
        // The first nonseed sign is fixed by 2-integrality of the formal q=1 trace.
        var type = typeof(GSOCharacterCatalog).Assembly.GetType("Chevie.GSOExchangeSign", throwOnError: true)!;
        var method = type.GetMethod("Sign", BindingFlags.Static | BindingFlags.NonPublic)!;
        Assert.Equal(expected, (int)method.Invoke(null, [height, 100_000])!);
    }

    private static GSOCharacterFamily Find(GSOCharacterCatalog catalog, Func<GSOCharacterFamily, bool> predicate)
    {
        for (var offset = 0; ;)
        {
            var page = catalog.Characters(offset);
            foreach (var row in page.Items) if (predicate(row)) return row;
            if (page.NextOffset is not int next) throw new InvalidOperationException("Expected native marked row.");
            offset = next;
        }
    }

    private static int CuspidalIndex(int witt)
    {
        var names = witt == 1 ? UnipotentValues.SOPlus(8).RowNames : UnipotentValues.SOMinus(8).RowNames;
        return Enumerable.Range(0, names.Count).Single(i =>
        {
            var symbol = new SOEvenFixedCharacter(4, witt, i).Symbol;
            return symbol.Upper.SequenceEqual(witt == 1 ? [0, 1, 2, 3] : new[] { 0, 1, 2 }) &&
                symbol.Lower.SequenceEqual(witt == 1 ? [] : new[] { 3 });
        });
    }

    private static Dictionary<string, Rational> NonsquarePoint(int field) =>
        new() { ["mu"] = new(1, field - 1), ["c"] = new(1, 2 * (field - 1)) };
}
