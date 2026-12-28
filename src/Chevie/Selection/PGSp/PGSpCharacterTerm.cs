namespace Chevie;

/// <summary>The dependent multiplier power after imposing the full scalar-center equation.</summary>
public sealed class PGSpMultiplierPower
{
    /// <summary>Formal multiplier argument, including its native structure.</summary>
    public CharacterArgument Argument { get; }
    /// <summary>Chosen solution zero or one.</summary>
    public int Solution { get; }
    /// <summary>Numerator constant solution·(q−1)−offset.</summary>
    public LaurentPolynomial Constant { get; }
    /// <summary>Weights of the free determinant starts; the exponent is (Constant−weights·k)/2.</summary>
    public IReadOnlyList<int> Weights { get; }
    internal PGSpMultiplierPower(CharacterArgument argument, PGSpCharacterFamily row) =>
        (Argument, Solution, Constant, Weights) = (argument, row.MultiplierSolution, row.MultiplierConstant, row.ScalarWeights);
}

/// <summary>One exact PGSp coefficient and its scalar-descended formal phase.</summary>
public sealed class PGSpCharacterTerm
{
    /// <summary>Exact rational polynomial coefficient in q.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>Free determinant arguments, with the dependent omega removed.</summary>
    public IReadOnlyList<CharacterArgument> Arguments { get; }
    /// <summary>Fixed quadratic and scalar-root powers from the GSp engine.</summary>
    public IReadOnlyList<GSpCharacterPower> Powers { get; }
    /// <summary>Explicit dependent multiplier argument and center solution.</summary>
    public PGSpMultiplierPower Multiplier { get; }
    internal PGSpCharacterTerm(GSpCharacterTerm term, PGSpCharacterFamily row)
    {
        Coefficient = term.Coefficient; Powers = term.Powers;
        Arguments = Array.AsReadOnly(term.Arguments.Take(term.Arguments.Count - 1).ToArray());
        Multiplier = new(term.Arguments[^1], row);
    }
}
