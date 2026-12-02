using Chevie;

namespace Chevie.Tests;

public class PolynomialTests
{
    [Fact]
    public void PolynomialDivisionReconstructsDividendWithBoundedRemainder()
    {
        var x = Polynomial.Variable;
        var p = x.Pow(5) - 3 * x + 1;
        var divisor = x.Pow(2) + 1;
        var (quotient, remainder) = p.DivRem(divisor);
        Assert.Equal(p, divisor * quotient + remainder);
        Assert.True(remainder.Degree < divisor.Degree);
        Assert.Equal(new Polynomial(1, -2), remainder);
        Assert.Throws<DivideByZeroException>(() => p.DivRem(Polynomial.Zero));
    }

    [Fact]
    public void PolynomialOwnsItsCoefficientsAndTrimsZeros()
    {
        Rational[] coefficients = [1, 2, 0];
        var p = new Polynomial(coefficients);
        coefficients[0] = 7;
        Assert.Equal(1, p.Degree);
        Assert.Equal((Rational)1, p[0]);
        Assert.Equal(p, new Polynomial(1, 2));
        Assert.Equal(-1, Polynomial.Zero.Degree);
        Assert.Equal((Rational)0, p[200]);
    }

    [Fact]
    public void LaurentNormalizationPreservesValuationAndEquality()
    {
        var p = new LaurentPolynomial(new Rational[] { 0, 2, 0 }, -3);
        Assert.Equal(-2, p.Valuation);
        Assert.Equal(-2, p.Degree);
        Assert.Equal((Rational)2, p[-2]);
        Assert.Equal((Rational)0, p[0]);
        Assert.Equal(2 * LaurentPolynomial.Variable.Pow(-2), p);
        Assert.Equal(LaurentPolynomial.Zero, p - p);
        Assert.Equal(0, (p - p).Valuation);
    }

    [Fact]
    public void LaurentArithmeticMatchesExactSpecialization()
    {
        var q = LaurentPolynomial.Variable;
        var p = (q - 1).Pow(3) * (q + 1);
        Assert.Equal((Rational)32, p.Evaluate(3));
        Assert.Equal(new Rational(7, 2), (q + 1 + q.Pow(-1)).Evaluate(new Rational(1, 2)));
        Assert.Equal(LaurentPolynomial.One, q.Pow(int.MinValue) * q.Pow(int.MaxValue) * q);
        Assert.Equal((q - 1).Pow(3), p.DivideExact(q + 1));
        Assert.Throws<ArithmeticException>(() => p.DivideExact(q + 2));
        Assert.Throws<DivideByZeroException>(() => q.Pow(-1).Evaluate(0));
        Assert.Throws<NotSupportedException>(() => (q + 1).Pow(-1));
    }

    [Fact]
    public void SubstitutionAndRationalCoefficientsStayExact()
    {
        var q = LaurentPolynomial.Variable;
        var p = new Rational(1, 2) * q.Pow(2);
        Assert.Equal(new Rational(1, 2) + q + new Rational(1, 2) * q.Pow(2), p.Substitute(q + 1));
        Assert.Equal(4 * q.Pow(-2), q.Pow(-2).Substitute(new Rational(1, 2) * q));
        Assert.Equal("q^2 - 1", (q.Pow(2) - 1).ToString());
    }
}
