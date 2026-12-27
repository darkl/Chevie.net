using System.Numerics;
using static Chevie.DeterminantArithmetic;
using static Chevie.TypeAClassPhases;

namespace Chevie;

// CentralLattice.ts and CentralKernel.ts (MIT, see PROVENANCE.md).
// Q = q−ε. Only the prime-to-characteristic part u of the kernel m
// acts on geometric points, while m still labels scalar extensions.
internal sealed class DeterminantLattice
{
    private readonly TypeAFieldBranch branch;
    private readonly BigInteger q;
    private readonly BigInteger geometricOrder;
    private readonly BigInteger[] zero;
    internal CentralTorusBasis Basis { get; }
    internal BigInteger Period { get; }

    internal DeterminantLattice(TypeAFieldBranch branch, BigInteger q)
    {
        this.branch = branch;
        this.q = q;
        Period = q - branch.Step;
        Basis = new(branch, q);
        zero = new BigInteger[branch.Frobenius.Count];
        var p = PrimePower.Validate(q).Characteristic;
        geometricOrder = branch.KernelOrder;
        while (geometricOrder % p == 0) geometricOrder /= p;
    }

    internal Rational Scalar(int obstruction)
    {
        if ((uint)obstruction >= branch.ObstructionCount)
            throw new ArgumentOutOfRangeException(nameof(obstruction));
        var modulus = geometricOrder * Period;
        var multiplier = Inverse(branch.KernelOrder / geometricOrder, modulus);
        return new(Mod(obstruction * multiplier, modulus), modulus);
    }

    internal Rational[] Point(int obstruction, IReadOnlyList<BigInteger>? digits = null) =>
        Basis.Point(-branch.Step * Period * Scalar(obstruction), digits);

    internal Rational[] CheckedPoint(Rational scalar, IReadOnlyList<Rational> torus)
    {
        var b = branch.KernelCoordinates;
        if (torus.Count != b.Count)
            throw new ArgumentException("Supply one point per central direction.", nameof(torus));
        var point = torus.Select(ModuloOne).ToArray();
        for (var i = 0; i < b.Count; i++)
        {
            var error = branch.Step * Period * scalar * b[i] - point[i];
            for (var j = 0; j < b.Count; j++) error += q * branch.Frobenius[i][j] * point[j];
            if (!error.IsInteger)
                throw new ArgumentException("The torus point has the wrong Frobenius discrepancy.", nameof(torus));
        }
        return point;
    }

    internal Rational[] Translate(Rational[] point, Rational shift) =>
        point.Select((x, i) => ModuloOne(x + shift * branch.KernelCoordinates[i])).ToArray();

    internal (int Obstruction, Rational[] Torus, Rational Shift) LiftClass(
        Rational scalar, IReadOnlyList<Rational> torus, BigInteger determinant)
    {
        var point = CheckedPoint(scalar, torus);
        var u = geometricOrder;
        var g = branch.ObstructionCount;
        if (!(scalar * u * Period).IsInteger ||
            !(scalar * branch.Dimension - new Rational(determinant, Period)).IsInteger)
            throw new ArgumentException("The correcting scalar is incompatible with the determinant or kernel.", nameof(scalar));
        var obstruction = (int)Mod(Integer(scalar * branch.KernelOrder * Period), g);
        var target = Scalar(obstruction);
        var delta = Integer((scalar - target) * u * Period);
        // Solve Q a ≡ delta modulo u before minimizing over the rational kernel.
        var a = Mod(delta / g * Inverse(Period / g, u / g), u / g);
        var shift = new Rational(a, u);
        return (obstruction, Translate(point, shift), target - scalar + shift);
    }

    internal BigInteger Pair(IReadOnlyList<BigInteger> weight)
    {
        var value = BigInteger.Zero;
        for (var i = 0; i < weight.Count; i++) value += branch.KernelCoordinates[i] * weight[i];
        return value;
    }

    internal BigInteger[] Weight(IReadOnlyList<BigInteger>? weight) => Basis.Normalize(weight ?? zero).Weight;

    internal (BigInteger[] Weight, int Extension, Rational Shift) LiftCharacter(
        IReadOnlyList<BigInteger>? weight, BigInteger? scalarWeight, BigInteger exponent)
    {
        weight ??= zero;
        var (normalized, correction) = Basis.Normalize(weight);
        var u = geometricOrder;
        var g = branch.ObstructionCount;
        var m = branch.KernelOrder;
        var ell = branch.DeterminantIndex;
        var s = scalarWeight ?? -exponent;
        if ((s + exponent) % Period != 0)
            throw new ArgumentException("The scalar weight must cancel the full central character.", nameof(scalarWeight));
        var delta = Pair(weight) - s;
        if (delta % u != 0)
        {
            if (scalarWeight.HasValue || delta % g != 0)
                throw new ArgumentException("The central character must kill the geometric kernel.", nameof(scalarWeight));
            s += Period * Mod(delta / g * Inverse(Period / g, u / g), u / g);
        }

        // Replacing w by w − (qM−I)ᵗv adds (1−εq) v·b to the scalar weight.
        s -= branch.Step * Period * correction;
        var basis = Pair(normalized);
        var extension = (int)Mod((s - basis) / u * Inverse(m / u, ell), ell);
        if (branch.IsImage && extension != 0)
            throw new ArgumentException("A projective image requires trivial action on the special center.");
        var target = basis + (BigInteger)m * extension;
        var k = Mod((s - target) / (u * ell) * Inverse(branch.Dimension / (u * ell), Period / ell), Period / ell);
        return (normalized, extension, new Rational(k, Period));
    }
}
