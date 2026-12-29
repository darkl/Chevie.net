using System.Numerics;

namespace Chevie;

/// <summary>The exponent of i at a rational volume, in ordered four-set coordinates.</summary>
public sealed class SpinVolumeCongruence
{
    /// <summary>Constant term in the range 0 through 3.</summary>
    public int Offset { get; }
    /// <summary>Coefficients modulo four in the same order as the free orbits.</summary>
    public IReadOnlyList<int> Weights { get; }

    internal SpinVolumeCongruence(int offset, int[] weights) =>
        (Offset, Weights) = (offset & 3, Array.AsReadOnly(weights));

    /// <summary>Computes the exponent modulo four. A zero exponent means trivial action.</summary>
    /// <param name="residues">One integer per coordinate. The spectrum separately checks orbit admissibility.</param>
    public int Exponent(IReadOnlyList<BigInteger> residues)
    {
        ArgumentNullException.ThrowIfNull(residues);
        if (residues.Count != Weights.Count)
            throw new ArgumentException("Supply one residue per volume weight.", nameof(residues));
        var result = Offset;
        for (var i = 0; i < residues.Count; i++) result = (result + Weights[i] * (int)(residues[i] % 4)) & 3;
        return result;
    }

    internal SpinVolumeCongruence Shift(int quarters) =>
        quarters == 0 ? this : new(Offset + quarters, Weights.ToArray());

    // SpinConditions.ts and Selector.ts (MIT, PROVENANCE.md). The multiplier
    // exponent is one on the faithful chart. Reduce only after pulling back
    // through the affine weights, including the quarter-integral x offset.
    internal static SpinVolumeCongruence Create(SpinSpectrum spectrum)
    {
        var weights = new int[spectrum.Orbits.Coordinates.Count];
        if (spectrum.Kind == SpinCharacterKind.Paired)
            return new(PacketOffset(spectrum), weights);

        var q = spectrum.Catalog.QMod8;
        var faithful = spectrum.CoveringSign < 0;
        var offset = faithful
            ? 1 - (spectrum.Orientation ?? 1) + spectrum.First.Rank * (q - 1)
            : (spectrum.Second!.Rank * (q - 1) + 1 - spectrum.Second.WittSign);
        foreach (var (f, power) in spectrum.Factors.Zip(spectrum.Weights))
        {
            var m = f.Multiplicity;
            if (faithful) offset += m * (1 - f.Sign - f.Degree);
            var w = 2 * m * (faithful ? f.Sign : 1);
            offset += w * Quarters(power.Offset, q);
            if (power.Coordinate is int i) weights[i] = (weights[i] + w * Quarters(power.Slope, q)) & 3;
        }
        return new(offset, weights);
    }

    private static int Quarters(LaurentPolynomial value, int residue)
    {
        var exponent = value.Evaluate(residue);
        if (!exponent.IsInteger) throw new ArithmeticException("A marked exponent must be integral on this field branch.");
        return (int)(exponent.Numerator % 4);
    }

    // At −1 the ordinary slopes on the two sides cancel. The remaining
    // parity of (q^d − ε)/2 − ε(m Norm − exchange) uses Norm ≡ d mod 2.
    private static int PacketOffset(SpinSpectrum spectrum)
    {
        var field = spectrum.Catalog.Field;
        var offset = 0;
        foreach (var c in spectrum.Orbits.Coordinates)
        {
            var pool = c.Pool;
            var odd = pool.NegationSign(field.MinusOneSign) == -1;
            if (spectrum.CoveringSign == -1 && pool.Degree % 2 != 0) odd = !odd;
            if ((odd ^ pool.Exchanged) && c.First.Sum() % 2 != 0) offset += 2;
        }
        if (spectrum.CoveringSign == -1) return offset + ReturnOffset(spectrum);
        if (spectrum.First.Rank == 0) return offset;
        var sign = spectrum.First.WittSign * field.MinusPower(spectrum.First.Rank);
        if (spectrum.Orbits.OppositeSize % 2 != 0) sign *= field.TwoSign;
        return offset + 1 - sign;
    }

    // Pair the quadratic fixed symbol and exceptional planes with V₀.
    // The ordered return cocycle uses this part before the free scalar tori.
    internal static int ReturnOffset(SpinSpectrum spectrum)
    {
        var field = spectrum.Catalog.Field;
        var q = field.QMod8;
        return (spectrum.First.Rank * (q - 1) + spectrum.Orbits.OppositeSize * (-field.MinusOneSign * q - 1) / 2
            - (spectrum.Orientation == -1 ? 2 * q : 0)) & 3;
    }
}

/// <summary>Central descent on one spectrum, before any finite-field capacity test.</summary>
public sealed class SpinDescent
{
    /// <summary>False if the covering sign or a constant volume character excludes every tuple.</summary>
    public bool Allowed { get; }
    /// <summary>Remaining volume test, or null if eligibility is constant.</summary>
    public SpinVolumeCongruence? Congruence { get; }

    internal SpinDescent(bool allowed, SpinVolumeCongruence? volume)
    {
        Allowed = allowed;
        if (!allowed || volume == null) return;
        if (volume.Weights.All(w => w == 0)) Allowed = volume.Offset == 0;
        else Congruence = volume;
    }
}
