using System.Numerics;

namespace Chevie;

/// <summary>A center-trivial GO ordinary family on a marked branch of full rational PGO.</summary>
/// <remarks>The free exponents k retain their original signs and periods. The dependent exponent
/// is (MultiplierConstant − ScalarWeights·k)/2. The connected Clifford lifts already encode
/// the quadratic multiplier twist.</remarks>
public sealed class PGOCharacterFamily
{
    /// <summary>Native PGO ID in this dimension, Witt form and residue branch.</summary>
    public string Id { get; }
    /// <summary>Ordered symbols, marked determinant parities and connected and outer Clifford choices.</summary>
    public string Label { get; }
    /// <summary>Original GO row with its native ID, generator relations and ordered GSO and SO restrictions.</summary>
    public GOCharacterFamily Lift { get; }
    /// <summary>Free reciprocal orbits in determinant order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Orbits;
    /// <summary>+1 requires an even start and −1 requires an odd start.</summary>
    public IReadOnlyList<int> QuadraticSigns { get; }
    /// <summary>Names and signed torus moduli of the free starts, omitting the dependent multiplier.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Exact distinct-orbit requirements in each degree, sign and parity pool.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)> Capacities { get; }
    /// <summary>Scalar contribution from the fixed spaces and the spinor twist in the normalized SO chart.</summary>
    public LaurentPolynomial ScalarOffset { get; }
    /// <summary>Sizes of the determinant partitions, in free-coordinate order.</summary>
    public IReadOnlyList<int> ScalarWeights { get; }
    /// <summary>Native solution zero. The quadratic twist is included in the connected lift.</summary>
    public int MultiplierSolution => 0;
    /// <summary>The numerator constant −ScalarOffset for the native solution zero.</summary>
    public LaurentPolynomial MultiplierConstant { get; }
    /// <summary>Exact count of the parity-decorated family with its Clifford choices fixed.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Positive generic degree, unchanged by descent.</summary>
    public LaurentPolynomial Degree => Lift.Degree;

    private PGOCharacterFamily(FamilyIdentity identity, int index, GOCharacterFamily lift,
        ReciprocalDescent.Assignment parity, LaurentPolynomial offset, int[] weights)
    {
        (Lift, ScalarOffset, MultiplierConstant, Multiplicity) = (lift, offset, -offset, parity.Multiplicity);
        ScalarWeights = Array.AsReadOnly(weights);
        QuadraticSigns = Array.AsReadOnly(parity.Signs);
        Capacities = Array.AsReadOnly(parity.Capacities);
        Inputs = Array.AsReadOnly(lift.Inputs.Take(lift.Orbits.Count).ToArray());
        Label = lift.Label;
        if (parity.Signs.Length != 0)
        {
            var marks = string.Join(',', parity.Signs.Select(s => s == 1 ? "even" : "odd"));
            Label = Label.Insert(lift.Orthogonal.PrimaryLabelLength, " " + marks);
        }
        Id = identity.Id("character", index, Label);
    }

    // selection/orthogonal/Characters.ts. The ordered GO lifts already take
    // the graph orbits, including multiplier exchange and the two frames.
    internal static IEnumerable<PGOCharacterFamily> Enumerate(GOCharacterCatalog cover, FamilyIdentity identity)
    {
        var index = 0;
        foreach (var (lift, parity) in ReciprocalDescent.AssignedLifts(cover.Families, static r => r.Orbits, cover.QMod4))
        {
            var offset = GSOArguments.ScalarOffset(lift.Orthogonal);
            var weights = lift.Orthogonal.Factors.Select(f => f.Multiplicity).ToArray();
            if (ReciprocalDescent.CenterTrivial(offset, weights, parity.Signs, cover.QMod4))
                yield return new(identity, index++, lift, parity, offset, weights);
        }
    }

    internal (BigInteger[] Free, BigInteger Omega) LiftDigits(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        var omega = ReciprocalDescent.MultiplierExponent(fieldSize, digits, QuadraticSigns, ScalarWeights, MultiplierConstant);
        return (digits, omega);
    }

    // A supplied GO point can use either solution of the congruence. Keep
    // its actual Clifford extension and omega together when evaluating it.
    internal static void RequireTrivialCenter(GOCharacterFamily lift, BigInteger q, IReadOnlyList<BigInteger> digits)
    {
        var weight = GSOArguments.ScalarOffset(lift.Orthogonal).Evaluate(q).Numerator + 2 * digits[^1];
        for (var i = 0; i < lift.Orthogonal.Factors.Count; i++)
            weight += lift.Orthogonal.Factors[i].Multiplicity * digits[i];
        if (weight % (q - 1) != 0)
            throw new ArgumentException("The GO character acts nontrivially on rational scalars.", nameof(lift));
    }
}
