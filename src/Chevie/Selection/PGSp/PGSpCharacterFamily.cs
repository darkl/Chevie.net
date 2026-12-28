using System.Numerics;

namespace Chevie;

/// <summary>A center-trivial GSp character family descended to the full rational adjoint group.</summary>
/// <remarks>The free integer starts keep their parity marks. The dependent omega exponent is
/// (MultiplierConstant − ScalarWeights·k)/2; unreduced starts preserve the coupled generators.</remarks>
public sealed class PGSpCharacterFamily
{
    /// <summary>Native versioned PGSp character ID.</summary>
    public string Id { get; }
    /// <summary>Native fixed symbols, free partitions, parity labels and multiplier solution.</summary>
    public string Label { get; }
    /// <summary>Underlying GSp family, including its genuine GSp replay ID.</summary>
    public GSpCharacterFamily Lift { get; }
    /// <summary>Dual positive fixed symbol.</summary>
    public ReciprocalSymbol PositiveSymbol => Lift.PositiveSymbol;
    /// <summary>Canonical dual negative graph-orbit symbol, when present.</summary>
    public ReciprocalSymbol? NegativeSymbol => Lift.NegativeSymbol;
    /// <summary>Order of the underlying multiplier self-twist.</summary>
    public int TwistStabilizer => Lift.TwistStabilizer;
    /// <summary>Free determinant orbits in k1, k2, … order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Orbits;
    /// <summary>+1 requires an even start; −1 requires an odd start, in orbit order.</summary>
    public IReadOnlyList<int> QuadraticSigns { get; }
    /// <summary>Free coordinate names and moduli, with the dependent omega omitted.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Distinct parity-pool existence conditions in native order.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)> Capacities { get; }
    /// <summary>Fixed scalar contribution from the negative factor.</summary>
    public LaurentPolynomial ScalarOffset => Lift.ScalarOffset;
    /// <summary>Scalar weights of the free determinant starts.</summary>
    public IReadOnlyList<int> ScalarWeights => Lift.ScalarWeights;
    /// <summary>Zero or one, distinguishing the two center-trivial twists when the stabilizer is one.</summary>
    public int MultiplierSolution { get; }
    /// <summary>Exact numerator constant solution·(q−1)−ScalarOffset.</summary>
    public LaurentPolynomial MultiplierConstant { get; }
    /// <summary>Exact family size in the selected parity pools.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Positive generic degree, shared with the underlying GSp irreducible.</summary>
    public LaurentPolynomial Degree => Lift.Degree;

    internal PGSpCharacterFamily(FamilyIdentity identity, int index, GSpCharacterFamily lift,
        PGSpFamilies.Assignment assignment, int solution)
    {
        (Lift, MultiplierSolution, Multiplicity) = (lift, solution, assignment.Multiplicity);
        QuadraticSigns = Array.AsReadOnly(assignment.Signs);
        Capacities = Array.AsReadOnly(assignment.Capacities);
        Inputs = Array.AsReadOnly(lift.Inputs.Take(lift.Orbits.Count).ToArray());
        MultiplierConstant = solution * (LaurentPolynomial.Variable - 1) - lift.ScalarOffset;
        Label = lift.Label;
        if (lift.Orbits.Count != 0) Label += " " + string.Join(',', assignment.Signs.Select(s => s == 1 ? "even" : "odd"));
        if (lift.TwistStabilizer == 1) Label += " twist " + solution;
        Id = identity.Id("character", index, Label);
    }

    internal BigInteger Omega(BigInteger q, IReadOnlyList<BigInteger> digits)
    {
        ArgumentNullException.ThrowIfNull(digits);
        if (digits.Count != Orbits.Count) throw new ArgumentException("Supply every free determinant start.", nameof(digits));
        var numerator = MultiplierConstant.Evaluate(q);
        for (var i = 0; i < digits.Count; i++)
        {
            if (digits[i].IsEven != (QuadraticSigns[i] == 1))
                throw new ArgumentException("A determinant start has a different parity mark.", nameof(digits));
            numerator -= new Rational(ScalarWeights[i] * digits[i]);
        }
        var omega = numerator * new Rational(1, 2);
        if (!omega.IsInteger) throw new ArgumentException("No center-trivial multiplier on the supplied starts.", nameof(digits));
        return omega.Numerator;
    }
}
