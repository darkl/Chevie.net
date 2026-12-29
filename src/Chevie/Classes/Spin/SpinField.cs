using System.Numerics;

namespace Chevie;

// Quadratic signs in SignedSpinDomain.ts depend on the full field size,
// including the extension degree. Only marked starts need a native prime.
internal readonly struct SpinField
{
    internal int QMod8 { get; }
    internal int MinusOneSign => QMod8 % 4 == 1 ? 1 : -1;
    internal int TwoSign => QMod8 is 1 or 7 ? 1 : -1;
    internal int MinusPower(int exponent) => exponent % 2 == 0 ? 1 : MinusOneSign;

    internal static int NegationSign(int degree, int sign, int minusOneSign) =>
        degree % 2 == 0 ? sign : sign * minusOneSign;

    // Frobenius acts on a turn modulo one. Reduce the multiplier before
    // applying it so no power q^k is materialized for this comparison.
    internal static Rational Conjugate(Rational turn, BigInteger q, int power) =>
        TypeAClassPhases.ModuloOne(turn * BigInteger.ModPow(q, power, turn.Denominator));

    internal SpinField(int qMod8)
    {
        if (qMod8 is not (1 or 3 or 5 or 7)) throw new ArgumentOutOfRangeException(nameof(qMod8));
        QMod8 = qMod8;
    }

    internal void Check(BigInteger fieldSize, bool native)
    {
        PrimePower.Validate(fieldSize, native);
        if (fieldSize % 8 != QMod8)
            throw new ArgumentOutOfRangeException(nameof(fieldSize), "Use a field on this residue branch modulo eight.");
    }
}
