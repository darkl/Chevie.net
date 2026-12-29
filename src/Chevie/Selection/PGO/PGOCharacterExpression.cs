using System.Numerics;

namespace Chevie;

/// <summary>The marked multiplier argument and the exact exponent forced by scalar descent.</summary>
public sealed class PGOMultiplierPower
{
    /// <summary>Original formal argument of the GO or GSO multiplier character.</summary>
    public CharacterArgument Argument { get; }
    /// <summary>Native solution zero. The quadratic twist is already a connected Clifford choice.</summary>
    public int Solution { get; }
    /// <summary>Numerator constant equal to the negative scalar offset.</summary>
    public LaurentPolynomial Constant { get; }
    /// <summary>Free determinant weights in the exponent (Constant − Weights·k)/2.</summary>
    public IReadOnlyList<int> Weights { get; }

    internal PGOMultiplierPower(CharacterArgument argument, ProjectiveOrthogonalDescent descent) =>
        (Argument, Solution, Constant, Weights) = (argument, 0, descent.Constant, descent.Weights);
}

/// <summary>One ordered term in the common PGO and PSO scalar quotient chart, with the multiplier separated from free inputs.</summary>
public sealed class PGOCharacterTerm
{
    /// <summary>Exact polynomial coefficient with the field residue sign resolved.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>Free formal determinant arguments in native order.</summary>
    public IReadOnlyList<CharacterArgument> Arguments { get; }
    /// <summary>Ordered fixed powers of the lift, including scalar-root and spinor phases.</summary>
    public IReadOnlyList<GSpCharacterPower> Powers { get; }
    /// <summary>Dependent multiplier phase retained on this term.</summary>
    public PGOMultiplierPower Multiplier { get; }

    internal PGOCharacterTerm(LaurentPolynomial coefficient, IReadOnlyList<CharacterArgument> arguments,
        IReadOnlyList<GSpCharacterPower> powers, ProjectiveOrthogonalDescent descent)
    {
        Coefficient = coefficient;
        Powers = powers;
        Arguments = Array.AsReadOnly(arguments.Take(descent.Inputs.Count).ToArray());
        Multiplier = new(arguments[^1], descent);
    }
}

/// <summary>A selected PGO ordinary value on the canonical marked GO lift.</summary>
public sealed class PGOCharacterExpression
{
    private readonly GOCharacterCatalog cover;
    /// <summary>Center-trivial family with the connected and outer choices retained.</summary>
    public PGOCharacterFamily Character { get; }
    /// <summary>Full rational projective family with its marked lift.</summary>
    public PGOClassFamily Class { get; }
    /// <summary>Required odd residue modulo four.</summary>
    public int QMod4 => cover.QMod4;
    /// <summary>Underlying GO expression before substituting the dependent multiplier.</summary>
    public GOCharacterExpression Native { get; }
    /// <summary>Positive generic degree of the selected irreducible.</summary>
    public LaurentPolynomial Degree => Native.Degree;
    /// <summary>Complete ordered symbolic terms after imposing the scalar condition.</summary>
    public IReadOnlyList<PGOCharacterTerm> Terms { get; }

    internal PGOCharacterExpression(GOCharacterCatalog cover, PGOCharacterFamily row, PGOClassFamily column, int budget)
    {
        (this.cover, Character, Class) = (cover, row, column);
        Native = new(cover, row.Lift, column.Class.Lift, budget);
        Terms = Array.AsReadOnly(Native.Terms.Select(t =>
            new PGOCharacterTerm(t.Coefficient, t.Arguments, t.Powers, row.Descent)).ToArray());
    }

    /// <summary>Checks the lift and all unreduced determinant marks, then evaluates the complete exact trace.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Case-sensitive rational turns on the GO lift, including mu and c.</param>
    /// <param name="exponents">Original free determinant starts in character input order.</param>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        var point = new PGORepresentative(cover, Character, Class, fieldSize, eigenvalues, exponents);
        return Native.SpecializeValidated(point.Lift.Marked);
    }
}

/// <summary>One page of a complete PGO value with the original pair of native IDs.</summary>
/// <param name="Character">Selected character.</param><param name="Class">Selected projective class.</param>
/// <param name="QMod4">Odd field residue.</param><param name="Terms">Ordered term window.</param>
public sealed record PGOExpressionPage(PGOCharacterFamily Character, PGOClassFamily Class,
    int QMod4, OrdinaryPage<PGOCharacterTerm> Terms)
{
    /// <summary>Degree of the irreducible, independent of the window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}
