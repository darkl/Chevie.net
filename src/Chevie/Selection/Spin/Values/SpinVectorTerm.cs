namespace Chevie;

/// <summary>A localized SO contribution in the signed letters of the Spin class, before affine substitution.</summary>
public sealed class SpinVectorSourceTerm
{
    /// <summary>Polynomial coefficient before the optional quadratic character of −1.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>Determinant products in the order of <see cref="SpinSpectrum.Factors"/>.</summary>
    public IReadOnlyList<CharacterArgument> Arguments { get; }
    /// <summary>Prescribed quadratic powers on the class letters, independent of the free row marks.</summary>
    public IReadOnlyList<GSpCharacterPower> QuadraticPowers { get; }
    /// <summary>Whether the coefficient must be multiplied by (−1)^((q−1)/2).</summary>
    public bool QuadraticMinusOne { get; }

    internal SpinVectorSourceTerm(LaurentPolynomial coefficient, CharacterArgument[] arguments,
        GSpCharacterPower[] quadraticPowers, bool quadraticMinusOne) =>
        (Coefficient, Arguments, QuadraticPowers, QuadraticMinusOne) =
            (coefficient, Array.AsReadOnly(arguments), Array.AsReadOnly(quadraticPowers), quadraticMinusOne);
}

/// <summary>A power of a marked class argument in the compressed character coordinates.</summary>
/// <param name="Argument">A signed product in the reference eigenvalues and the order-four letter i.</param>
/// <param name="Coordinate">Zero-based character input multiplying the exponent, or null for a fixed power.</param>
/// <param name="Exponent">Exact polynomial exponent in q, integral on the field branch.</param>
public readonly record struct SpinCharacterPower(CharacterArgument Argument, int? Coordinate, LaurentPolynomial Exponent);

/// <summary>One symbolic contribution on the selected residue branch, in native source order.</summary>
public sealed class SpinVectorTerm
{
    /// <summary>Coefficient after taking the field-dependent signs of −1.</summary>
    public LaurentPolynomial Coefficient { get; }
    /// <summary>Nonzero powers in first occurrence order after applying the character weights.</summary>
    public IReadOnlyList<SpinCharacterPower> Powers { get; }

    // Phases.ts and PacketTerms.ts (MIT, PROVENANCE.md). Cancellation
    // removes a letter immediately, so it may reappear later in the order.
    internal SpinVectorTerm(SpinVectorSourceTerm term, SpinSpectrum source)
    {
        var powers = new List<SpinCharacterPower>();
        for (var i = 0; i < term.Arguments.Count; i++)
        {
            var weight = source.Weights[i];
            if (weight.Coordinate is int k) Add(term.Arguments[i], k, weight.Slope);
            Add(term.Arguments[i], null, weight.Offset);
        }
        foreach (var p in term.QuadraticPowers) Add(p.Argument, null, p.Exponent);

        var field = source.Catalog.Field;
        var negative = term.QuadraticMinusOne && field.MinusOneSign == -1;
        // The fixed offsets have denominator dividing four, hence their
        // parity is determined by q modulo eight. A free digit remains formal.
        var index = powers.FindIndex(p => p.Coordinate == null && p.Argument is CharacterArgument.Constant { Value: -1 });
        if (index >= 0)
        {
            var exponent = powers[index].Exponent.Evaluate(field.QMod8);
            if (!exponent.IsInteger) throw new InvalidOperationException("Expected an integral fixed power of −1.");
            negative ^= !exponent.Numerator.IsEven;
            powers.RemoveAt(index);
        }
        Coefficient = negative ? -term.Coefficient : term.Coefficient;
        Powers = powers.AsReadOnly();

        void Add(CharacterArgument argument, int? coordinate, LaurentPolynomial exponent)
        {
            if (exponent.IsZero || argument is CharacterArgument.Constant { Value: 1 }) return;
            var position = powers.FindIndex(p => p.Coordinate == coordinate && p.Argument.Equals(argument));
            if (position < 0) powers.Add(new(argument, coordinate, exponent));
            else
            {
                exponent += powers[position].Exponent;
                if (exponent.IsZero) powers.RemoveAt(position);
                else powers[position] = new(argument, coordinate, exponent);
            }
        }
    }
}
