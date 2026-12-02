using System.Numerics;
using Chevie;

namespace Chevie.Tests;

public class RationalTests
{
    [Fact]
    public void NormalizesSignAndDefaultZero()
    {
        Assert.Equal(new Rational(-2, 3), new Rational(4, -6));
        Assert.Equal(Rational.Zero, default(Rational));
        Assert.Equal(BigInteger.One, default(Rational).Denominator);
        Assert.Equal(new Rational(1, 2).GetHashCode(), new Rational(2, 4).GetHashCode());
        Assert.Equal("0", new Rational(0, -73).ToString());
    }

    [Fact]
    public void KeepsArbitraryPrecisionThroughCancellation()
    {
        var huge = BigInteger.Pow(10, 100) + 7;
        var x = new Rational(huge, 3);
        Assert.Equal(new Rational(1, 3), x - new Rational(huge - 1, 3));
        Assert.Equal(new Rational(huge), x * 3);
        Assert.Equal(Rational.One, x / x);
    }

    [Fact]
    public void ArithmeticOrderingAndNegativePowersAreExact()
    {
        var half = new Rational(1, 2);
        Assert.Equal(new Rational(5, 6), half + new Rational(1, 3));
        Assert.Equal(new Rational(-1, 6), new Rational(1, 3) - half);
        Assert.Equal(new Rational(8, 27), new Rational(3, 2).Pow(-3));
        Assert.True(new Rational(-7, 3) < -2);
        Assert.Equal(Rational.One, new Rational(-1).Pow(int.MinValue));
        Assert.Equal(Rational.One, Rational.Zero.Pow(0));
    }

    [Theory]
    [InlineData(" -12 / 18 ", "-2/3")]
    [InlineData("123456789012345678901234567890", "123456789012345678901234567890")]
    public void ParsesExactIntegersAndFractions(string source, string expected)
    {
        Assert.Equal(expected, Rational.Parse(source).ToString());
    }

    [Fact]
    public void RejectsUndefinedArithmeticAndInvalidText()
    {
        Assert.Throws<DivideByZeroException>(() => new Rational(1, 0));
        Assert.Throws<DivideByZeroException>(() => Rational.One / Rational.Zero);
        Assert.Throws<DivideByZeroException>(() => Rational.Zero.Pow(-1));
        Assert.False(Rational.TryParse("1/0", out _));
        Assert.False(Rational.TryParse("1/2/3", out _));
        Assert.False(Rational.TryParse("0.1", out _));
    }
}
