using System.Numerics;
using static Chevie.TypeAClassPhases;

namespace Chevie;

/// <summary>A validated tuple of canonical starts on a single Spin orbit profile.</summary>
public sealed class SpinOrbitRepresentative
{
    /// <summary>Profile carrying the signed returns and partition marks.</summary>
    public SpinOrbitFamily Family { get; }
    /// <summary>Odd prime power used to form the cyclic coordinates.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Normalized multiplier in turns, zero or 1/(q−1).</summary>
    public Rational Multiplier { get; }
    /// <summary>Copied canonical residues in coordinate order.</summary>
    public IReadOnlyList<BigInteger> Residues { get; }
    /// <summary>Marked eigenvalues or dual starts in exact turns in the same order.</summary>
    public IReadOnlyList<Rational> Phases { get; }

    internal SpinOrbitRepresentative(SpinOrbitFamily family, BigInteger fieldSize, Rational multiplier,
        BigInteger[] residues, Rational[] phases) =>
        (Family, FieldSize, Multiplier, Residues, Phases) =
            (family, fieldSize, multiplier, Array.AsReadOnly(residues), Array.AsReadOnly(phases));
}

// OrbitStarts.ts and PairedSpectrum.ts (MIT, see PROVENANCE.md).
// Direct replay and enumeration use the same primitive-start test.
internal sealed class SpinOrbitStarts
{
    private static readonly Rational Half = new(1, 2);
    private readonly SpinOrbitFamily family;
    private readonly BigInteger q;
    private readonly Rational multiplier;
    private readonly BigInteger[] moduli;

    internal SpinOrbitStarts(SpinOrbitFamily family, BigInteger fieldSize)
    {
        family.Catalog.CheckField(fieldSize, native: true);
        (this.family, q) = (family, fieldSize);
        multiplier = family.Catalog.CoveringSign == 1 ? Rational.Zero : new Rational(1, q - 1);
        moduli = family.Coordinates.Select(c => c.Modulus.Evaluate(fieldSize).Numerator).ToArray();
    }

    internal SpinOrbitRepresentative Check(IReadOnlyList<BigInteger> residues)
    {
        ArgumentNullException.ThrowIfNull(residues);
        var digits = residues.ToArray();
        if (digits.Length != moduli.Length)
            throw new ArgumentException("Supply one residue per free orbit.", nameof(residues));
        var phases = new Rational[digits.Length];
        for (var i = 0; i < digits.Length; i++)
        {
            if ((family.Coordinates[i].Increasing && digits[i - 1] >= digits[i]) ||
                !Canonical(i, digits[i], out phases[i]))
                throw new ArgumentException("Use increasing canonical starts within each primitive orbit pool.", nameof(residues));
        }
        return new(family, q, multiplier, digits, phases);
    }

    internal IEnumerable<SpinOrbitRepresentative> Enumerate()
    {
        if (family.Count(q).IsZero) yield break;
        var digits = new BigInteger[moduli.Length];
        var phases = new Rational[moduli.Length];
        foreach (var point in Visit(0)) yield return point;

        IEnumerable<SpinOrbitRepresentative> Visit(int i)
        {
            if (i == moduli.Length)
            {
                yield return new(family, q, multiplier, [.. digits], [.. phases]);
                yield break;
            }
            var first = family.Coordinates[i].Increasing ? digits[i - 1] + 1 : BigInteger.Zero;
            for (var k = first; k < moduli[i]; k++)
            {
                if (!Canonical(i, k, out phases[i])) continue;
                digits[i] = k;
                foreach (var point in Visit(i + 1)) yield return point;
            }
        }
    }

    internal static Rational Phase(BigInteger k, BigInteger modulus, Rational multiplier, int sign, bool exchanged)
    {
        var numerator = new Rational(k);
        if (exchanged) numerator += Half;
        if (sign == -1) numerator += multiplier;
        return numerator / modulus;
    }

    private bool Canonical(int i, BigInteger k, out Rational start)
    {
        start = default;
        var modulus = moduli[i];
        if (k.Sign < 0 || k >= modulus) return false;
        var pool = family.Coordinates[i].Pool;
        var separate = pool.QuadraticSign.HasValue && !pool.Exchanged;
        if (separate && k.IsEven != (pool.QuadraticSign == 1)) return false;

        start = Phase(k, modulus, multiplier, pool.Sign, pool.Exchanged);

        // Compare all four translates of each conjugate with the marked
        // start. Equality detects a short return or a two-point orbit.
        // When negation exchanges quadratic signs, minimize on squares only.
        var squareSide = separate && modulus % 4 == 2;
        var y = start;
        for (var power = 0; power < pool.Degree; power++)
        {
            var inverse = ModuloOne(multiplier - y);
            if ((power != 0 && y <= start) || inverse <= start) return false;
            if (!squareSide && (ModuloOne(y + Half) <= start || ModuloOne(inverse + Half) <= start)) return false;
            if (power + 1 < pool.Degree) y = ModuloOne(y * q);
        }
        return true;
    }
}
