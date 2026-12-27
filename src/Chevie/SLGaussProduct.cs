using System.Numerics;

namespace Chevie;

/// <summary>Formal product of Gauss sums over the nontrivial characters of a cyclic group of order d.</summary>
/// <param name="Order">The divisor d of the self-twist order.</param>
/// <param name="Power">The exponent n/d of the whole product.</param>
public readonly record struct SLGaussProduct(int Order, int Power)
{
    // Each pair of inverse characters contributes its value at −1.
    // Only the parity of period / Order matters for this sign.
    internal int InversePairSign(BigInteger period)
    {
        var k = Order / 2;
        return (period / Order * k * (k - 1) / 2 * Power).IsEven ? 1 : -1;
    }

    // TsChevie, LinearTraceGauss.ts (MIT, see PROVENANCE.md). Pair inverse characters
    // and apply Hasse–Davenport to the remaining quadratic sum over an extension.
    internal Cyclotomic Evaluate(BigInteger q, (long Prime, int Exponent) field, int squareClass, int maximumTerms)
    {
        if (Order % 2 != 0)
            return new Rational(BigInteger.Pow(q, checked((Order - 1) * Power / 2)));

        // The validated order divides q − 1, so an even order forces odd characteristic.
        var (p, extension) = field;
        var k = Order / 2;
        var exponent = checked(extension * Power);
        var sign = InversePairSign(q - 1);
        if (Power % 2 != 0) sign *= extension % 2 == 0 ? -squareClass : squareClass;
        var quadraticSquare = p % 4 == 1 ? p : -p;
        var scalar = sign * BigInteger.Pow(q, (k - 1) * Power) * BigInteger.Pow(quadraticSquare, exponent / 2);
        if (exponent % 2 == 0) return new Rational(scalar);
        if (p > maximumTerms)
            throw new InvalidOperationException("The prime-field Gauss sum exceeds maximumTerms.");

        var coefficients = Enumerable.Repeat<Rational>(-1, (int)p).ToArray();
        coefficients[0] = 0;
        for (long t = 1; t < p; t++) coefficients[t * t % p] = 1;
        return new Cyclotomic((int)p, coefficients) * new Rational(scalar);
    }
}
