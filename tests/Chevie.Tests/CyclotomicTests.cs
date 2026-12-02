using Chevie;

namespace Chevie.Tests;

public class CyclotomicTests
{
    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)]
    [InlineData(5)] [InlineData(6)] [InlineData(8)] [InlineData(10)]
    [InlineData(12)] [InlineData(15)] [InlineData(24)] [InlineData(30)]
    public void PrimitiveRootsHaveExactOrderAndReduceByTheirMinimalPolynomial(int order)
    {
        var z = Cyclotomic.RootOfUnity(order);
        Assert.Equal(Cyclotomic.One, z.Pow(order));
        for (var k = 1; k < order; k++) Assert.NotEqual(Cyclotomic.One, z.Pow(k));
        var phi = Cyclotomic.Polynomial(order);
        var evaluated = Cyclotomic.Zero;
        for (var k = phi.Degree; k >= 0; k--) evaluated = evaluated * z + phi[k];
        Assert.True(evaluated.IsZero);
        Assert.Equal(z.Pow(-1), z.Conjugate());
        Assert.Equal(Cyclotomic.One, z * z.Inverse());
    }

    [Fact]
    public void CharacterizesRootsAndMixedFieldsFromTheReferenceAPI()
    {
        var e3 = Cyclotomic.RootOfUnity(3);
        var e4 = Cyclotomic.RootOfUnity(4);
        var e6 = Cyclotomic.RootOfUnity(6);
        var e12 = Cyclotomic.RootOfUnity(12);
        Assert.Equal((Cyclotomic)(-1), e4.Pow(2));
        Assert.Equal(e6 - 1, e6.Pow(2));
        Assert.Equal(e12.Pow(7), e3 * e4);
        Assert.Equal(Cyclotomic.One, e3 * e4 * e12.Pow(5));
        Assert.Equal((Cyclotomic)new Rational(-1, 2), new Rational(1, 2) * (e3 + e3.Conjugate()));
        var mixed = new Rational(2, 3) + e3 * e4;
        Assert.Equal(new Rational(2, 3) + e12.Pow(5), mixed.Conjugate());
        Assert.Equal(mixed, mixed.Conjugate().Conjugate());
    }

    [Fact]
    public void EqualityAndHashingAreIndependentOfTheAmbientField()
    {
        var a = Cyclotomic.RootOfUnity(3);
        var b = Cyclotomic.RootOfUnity(6) - 1;
        var c = Cyclotomic.RootOfUnity(12).Pow(4);
        Assert.Equal(a, b);
        Assert.Equal(a, c);
        Assert.Equal(a.GetHashCode(), b.GetHashCode());
        Assert.Equal(a.GetHashCode(), c.GetHashCode());
        Assert.Single(new HashSet<Cyclotomic> { a, b, c });
        Assert.Equal(3, b.Conductor);
        Assert.Equal((Rational)(-1), (a + a.Pow(2)).RationalValue);
    }

    [Fact]
    public void InvertsANontrivialFieldElementAndRetainsRationalCoefficients()
    {
        var z = Cyclotomic.RootOfUnity(5);
        var a = z + new Rational(1, 2);
        Assert.Equal(Cyclotomic.One, a * a.Inverse());
        Assert.Equal(a, a.Pow(-3) * a.Pow(4));
        Assert.Equal((Cyclotomic)1, Cyclotomic.RootOfUnity(4).Pow(int.MinValue));
        Assert.Throws<DivideByZeroException>(() => Cyclotomic.Zero.Inverse());
        Assert.Throws<DivideByZeroException>(() => Cyclotomic.One / Cyclotomic.Zero);
        Assert.Throws<InvalidOperationException>(() => z.RationalValue);
        Assert.Throws<ArgumentOutOfRangeException>(() => Cyclotomic.RootOfUnity(0));
    }

    [Fact]
    public void CyclotomicPolynomialsFactorXToTheNMinusOne()
    {
        for (var n = 1; n <= 20; n++)
        {
            var product = Polynomial.One;
            for (var d = 1; d <= n; d++)
                if (n % d == 0) product *= Cyclotomic.Polynomial(d);
            Assert.Equal(Polynomial.Variable.Pow(n) - 1, product);
        }
    }
}
