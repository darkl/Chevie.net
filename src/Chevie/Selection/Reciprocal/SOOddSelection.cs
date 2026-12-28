using System.Numerics;

namespace Chevie;

/// <summary>Ordinary character evaluation for the odd SO reciprocal catalog.</summary>
public static class SOOddSelection
{
    /// <summary>Expands a selected row on a rational Jordan family in SO(2n + 1) at odd q.</summary>
    /// <param name="selector">A catalog from <see cref="OrdinaryCharacterSelector.SOOdd"/>.</param>
    /// <param name="characterId">Character ID belonging to this catalog.</param>
    /// <param name="classId">Class ID belonging to this catalog.</param>
    /// <param name="maximumTerms">Positive native expansion budget.</param>
    public static SOOddCharacterExpression Expression(this ReciprocalFamilySelector selector,
        string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(selector);
        var row = selector.Row(characterId);
        var column = selector.Column(classId);
        if (column.OddClass == null) throw new ArgumentException("An odd SO selector is required.", nameof(selector));
        return selector.OddExpression.Get((row.Id, column.Id, maximumTerms), () =>
            new(column.OddClass.Value, row.Orbits.Select(p => new SpCharacterFactor(p.Name, p.Degree, p.Sign,
                p.Partition.ToArray())).ToArray(), Residual(row.Positive), Residual(row.Negative), maximumTerms: maximumTerms));

        static SpResidualCharacter? Residual(ReciprocalSymbol? s) =>
            s is null || s.Rank == 0 ? null : new(s.Rank, s.Index);
    }

    /// <summary>Checks supplied class turns and dual exponents, then evaluates a selected odd SO value exactly.</summary>
    /// <param name="selector">A catalog from <see cref="OrdinaryCharacterSelector.SOOdd"/>.</param>
    /// <param name="characterId">Character ID belonging to this catalog.</param>
    /// <param name="classId">Class ID belonging to this catalog.</param>
    /// <param name="fieldSize">Odd prime power of arbitrary-precision size, with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Exactly the class names x1, x2, … with rational turns modulo one.</param>
    /// <param name="exponents">Ordered dual exponents k1, k2, …</param>
    /// <param name="maximumTerms">Positive native expansion budget.</param>
    public static (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        this ReciprocalFamilySelector selector, string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(selector);
        var column = selector.Column(classId);
        var phases = SelectorPhases.Named(eigenvalues, column.Orbits.Count, i => column.Orbits[i].Name);
        return selector.Expression(characterId, classId, maximumTerms).Specialize(fieldSize, phases, exponents);
    }
}

public partial class ReciprocalFamilySelector
{
    internal LastExpression<(string Row, string Column, int Limit), SOOddCharacterExpression> OddExpression { get; } = new();
}
