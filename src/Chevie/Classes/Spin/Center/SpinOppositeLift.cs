using System.Numerics;
using static Chevie.TypeAClassPhases;

namespace Chevie;

/// <summary>A prescribed power of a marked eigenvalue in the volume transport.</summary>
public sealed class SpinLiftPower
{
    /// <summary>Parameter name, or null for the constant −1.</summary>
    public string? Name { get; }
    /// <summary>Whether to negate the Frobenius conjugate before taking its reduced logarithm.</summary>
    public bool Negated { get; }
    /// <summary>Frobenius exponent of the named start.</summary>
    public int Frobenius { get; }
    /// <summary>Exact exponent applied to the reduced turn.</summary>
    public Rational Exponent { get; }

    internal SpinLiftPower(string? name, bool negated, int frobenius, Rational exponent) =>
        (Name, Negated, Frobenius, Exponent) = (name, negated, frobenius, exponent);
}

/// <summary>Conversion of V₀x to the reduced half-determinant lift over −g.</summary>
/// <remarks>The sign and powers are independent of an optional change of opposite reference.</remarks>
public sealed class SpinOppositeLift
{
    /// <summary>Constant sign from the original negative space and proper orientation.</summary>
    public int Sign { get; }
    /// <summary>Prescribed half powers in first-occurrence order, combining equal arguments.</summary>
    public IReadOnlyList<SpinLiftPower> Powers { get; }

    // SpinClassTransport.ts and SpinPhases.ts (MIT, PROVENANCE.md).
    // y + 1/2 and the reduced logarithm of −α differ by an integer.
    // Only odd multiplicities contribute to the resulting covering sign.
    internal SpinOppositeLift(SpinClassFusion fusion, SpinFreePrimary[] free)
    {
        var v = fusion.Projection;
        var parity = (v.Negative?.Dimension ?? 0) / 2 + (v.Orientation == SOOrientation.Odd ? 1 : 0);
        Sign = parity % 2 == 0 ? 1 : -1;
        var terms = new Dictionary<(string? Name, bool Negated, int Power), int>();
        var keys = new List<(string? Name, bool Negated, int Power)>();
        for (var i = 0; i < free.Length; i++)
        {
            if (free[i].Block.Multiplicity % 2 == 0) continue;
            var (name, negated) = fusion.FreeParameters[i];
            for (var k = 0; k < free[i].Block.Degree; k++)
            {
                Add((name, negated, k), 1);
                Add((name, !negated, k), -1);
                Add((null, false, 0), 1);
            }
        }
        Powers = Array.AsReadOnly(keys.Where(k => terms[k] != 0).Select(k =>
            new SpinLiftPower(k.Name, k.Negated, k.Power, new Rational(terms[k], 2))).ToArray());

        void Add((string? Name, bool Negated, int Power) key, int amount)
        {
            if (!terms.TryGetValue(key, out var value)) keys.Add(key);
            terms[key] = value + amount;
        }
    }

    internal int Evaluate(BigInteger q, IReadOnlyDictionary<string, Rational> values)
    {
        var half = new Rational(1, 2);
        var angle = Rational.Zero;
        foreach (var p in Powers)
        {
            var turn = p.Name == null ? half : ModuloOne(SpinField.Conjugate(values[p.Name], q, p.Frobenius)
                + (p.Negated ? half : Rational.Zero));
            angle += p.Exponent * turn;
        }
        var twice = angle * 2;
        if (!twice.IsInteger) throw new InvalidOperationException("Volume transport must give a covering sign.");
        return twice.Numerator.IsEven ? Sign : -Sign;
    }
}
