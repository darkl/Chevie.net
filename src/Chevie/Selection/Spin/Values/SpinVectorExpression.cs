using System.Numerics;

namespace Chevie;

/// <summary>One vector-source Spin character on a signed class, possibly after central descent.</summary>
/// <remarks>Each source contribution has one term at the same position in the compressed expression.
/// The covering lift and the spinor of the transporter remain part of the class mark.</remarks>
public sealed class SpinVectorExpression
{
    /// <summary>Ordered vector row in the chosen finite group.</summary>
    public SpinCharacterFamily Character { get; }
    /// <summary>Class with its signed primary, proper orientation and lift orbit.</summary>
    public SpinClassFamily Class { get; }
    /// <summary>Positive degree of the individual restriction.</summary>
    public LaurentPolynomial Degree => Character.Degree;
    /// <summary>Connected positive SO label, absent when the fixed space is empty.</summary>
    public string? PlusOneLabel { get; }
    /// <summary>Selected connected negative SO label, absent when the fixed space is empty.</summary>
    public string? MinusOneLabel { get; }
    /// <summary>Connected negative labels over the odd-dimensional class, including both very-even choices.</summary>
    public IReadOnlyList<string> MinusOneChoices { get; }
    /// <summary>Localized SO contributions with their original determinant factors and residue signs.</summary>
    public IReadOnlyList<SpinVectorSourceTerm> SourceTerms { get; }
    /// <summary>Ordered terms in the compressed Spin coordinates of this field branch.</summary>
    public IReadOnlyList<SpinVectorTerm> Terms { get; }

    private readonly string? requestedLabel;

    internal SpinVectorExpression(SpinCharacterFamily character, SpinClassFamily column, int maximumTerms,
        string? minusOneLabel)
    {
        var source = character.Sources[0];
        if (source.Kind != SpinCharacterKind.Vector)
            throw new NotSupportedException("Only individual vector restrictions are supported. Paired and faithful rows require separate traces.");
        (Character, Class, requestedLabel) = (character, column, minusOneLabel);
        (PlusOneLabel, MinusOneLabel, MinusOneChoices, SourceTerms) =
            SpinVectorRestriction.Compute(character, column, maximumTerms, minusOneLabel);
        Terms = Array.AsReadOnly(SourceTerms.Select(t => new SpinVectorTerm(t, source)).ToArray());
    }

    /// <summary>Validates both canonical tuples and resolves all lift and character marks, including for zero values.</summary>
    /// <param name="fieldSize">Odd prime power in the selected residue, with characteristic at most 2⁵³ − 1.</param>
    /// <param name="character">Character starts in input order. Omit only for the empty tuple.</param>
    /// <param name="classCoordinates">Class starts in reference order before any side change.</param>
    public SpinVectorPoint Representative(BigInteger fieldSize, IReadOnlyList<BigInteger>? character = null,
        IReadOnlyList<BigInteger>? classCoordinates = null) =>
        new(this, Character.Representative(fieldSize, character), Class.Representative(fieldSize, classCoordinates), requestedLabel);

    /// <summary>Evaluates the exact phases at two canonical tuples, retaining the polynomial in q.</summary>
    /// <param name="fieldSize">Odd prime power in the selected residue, with characteristic at most 2⁵³ − 1.</param>
    /// <param name="character">Character starts in input order.</param>
    /// <param name="classCoordinates">Class starts in reference order.</param>
    public SpinVectorValue Specialize(BigInteger fieldSize, IReadOnlyList<BigInteger>? character = null,
        IReadOnlyList<BigInteger>? classCoordinates = null) =>
        Specialize(Representative(fieldSize, character, classCoordinates));

    /// <summary>Replays a validated point with the same character, class and connected column.</summary>
    /// <exception cref="ArgumentException">The selected row, class or connected label differs.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public SpinVectorValue Specialize(SpinVectorPoint point)
    {
        ArgumentNullException.ThrowIfNull(point);
        if (point.CharacterId != Character.Id || point.ClassId != Class.Id || point.MinusOneLabel != MinusOneLabel)
            throw new ArgumentException("Replay requires the same character, class and connected label.", nameof(point));

        var q = point.FieldSize;
        var values = Class.Reference.Eigenvalues(point.Class.Vector.Starts!);
        var digits = point.Character.Starts.Residues;
        Rational Phase(SpinVectorTerm term)
        {
            var phase = Rational.Zero;
            foreach (var p in term.Powers)
            {
                var turn = CharacterArguments.Phase(p.Argument, values, q);
                var exponent = p.Exponent.Evaluate(q);
                if (p.Coordinate is int i) exponent *= digits[i];
                phase += turn * exponent;
            }
            return phase;
        }

        var (value, contributions) = new CharacterPhases(q).SumTerms(Terms.Select(t => (t.Coefficient, Phase(t))),
            static (c, z) => new SpCharacterContribution(c, z));
        var polynomial = new SortedDictionary<int, Cyclotomic>();
        for (var i = 0; i < Terms.Count; i++)
            new CyclotomicHalfPolynomial(Terms[i].Coefficient, 0, contributions[i].Theta).AddTo(polynomial, Cyclotomic.One);
        return new(point, value, new(polynomial), contributions);
    }
}

/// <summary>An immutable marked vector restriction with both catalog IDs and its reduced covering lift.</summary>
public sealed class SpinVectorPoint
{
    /// <summary>Native row ID, including the central kernel and component choice.</summary>
    public string CharacterId { get; }
    /// <summary>Native class ID in the same finite image.</summary>
    public string ClassId => Class.Family.Id;
    /// <summary>Chosen connected negative column, if occupied.</summary>
    public string? MinusOneLabel { get; }
    /// <summary>Resolved character with central eigenvalues and ordered determinant exponents.</summary>
    public SpinCharacterRow Character { get; }
    /// <summary>Resolved class with transported vector and reduced covering lift.</summary>
    public SpinClassRepresentative Class { get; }
    /// <summary>Field size for both sets of marks.</summary>
    public BigInteger FieldSize => Character.Starts.FieldSize;

    // Replay the same explicit comparison request so the cached
    // expansion also serves the first marked specialization.
    internal string? RequestedLabel { get; }

    internal SpinVectorPoint(SpinVectorExpression expression, SpinCharacterRow character, SpinClassRepresentative column,
        string? requestedLabel)
    {
        (CharacterId, MinusOneLabel) = (expression.Character.Id, expression.MinusOneLabel);
        (Character, Class, RequestedLabel) = (character, column, requestedLabel);
    }
}

/// <summary>Exact vector restriction after pairing the marked phases.</summary>
/// <param name="Point">Resolved character and class.</param>
/// <param name="Value">Ordinary character value at the marked field size.</param>
/// <param name="Polynomial">Phase-resolved expression with q still formal.</param>
/// <param name="Terms">Specialized contributions in symbolic order, including vanishing coefficients.</param>
public sealed record SpinVectorValue(SpinVectorPoint Point, Cyclotomic Value, CyclotomicHalfPolynomial Polynomial,
    IReadOnlyList<SpCharacterContribution> Terms)
{
    /// <summary>Degree at the marked field size.</summary>
    public BigInteger Degree => Point.Character.Degree;
}
