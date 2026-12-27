using System.Numerics;

namespace Chevie;

internal static class DeterminantArithmetic
{
    internal static BigInteger Integer(Rational value) => value.IsInteger ? value.Numerator
        : throw new InvalidOperationException("Expected an integral determinant coordinate.");

    internal static BigInteger Mod(BigInteger value, BigInteger modulus)
    {
        var residue = value % modulus;
        return residue.Sign < 0 ? residue + modulus : residue;
    }

    // The reduced residue and modulus are coprime. Modulus one gives the unique zero digit.
    internal static BigInteger Inverse(BigInteger value, BigInteger modulus)
    {
        var a = modulus;
        var b = Mod(value, modulus);
        var x = BigInteger.Zero;
        var y = BigInteger.One;
        while (b != 0)
        {
            var q = a / b;
            (a, b) = (b, a - q * b);
            (x, y) = (y, x - q * y);
        }
        if (!a.IsOne) throw new InvalidOperationException("Expected coprime determinant factors.");
        return Mod(x, modulus);
    }
}
