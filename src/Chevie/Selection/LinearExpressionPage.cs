namespace Chevie;

/// <summary>One page of a GL or GU ordinary expression with the complete ordered orbit labels.</summary>
/// <typeparam name="TFactor">Dual orbit type.</typeparam>
/// <typeparam name="TClass">Jordan class type.</typeparam>
/// <typeparam name="TTerm">Term type with linear or signed norm arguments.</typeparam>
/// <param name="Character">Selected row, including its ID, factors and disjointness conditions.</param>
/// <param name="Class">Selected column, including its ID and Jordan class conditions.</param>
/// <param name="Terms">Ordered summands in the requested window.</param>
public sealed record LinearExpressionPage<TFactor, TClass, TTerm>(
    LinearCharacterFamily<TFactor> Character, LinearClassFamily<TClass> Class, OrdinaryPage<TTerm> Terms)
{
    /// <summary>Degree of the selected character, independent of the term window.</summary>
    public LaurentPolynomial Degree => Character.Degree;
}

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Reads GL terms for two family IDs at a zero-based offset with a positive page limit.</summary>
    /// <remarks>The selector's expansion budget applies to the whole expression. Continue with
    /// the same IDs and the returned <see cref="OrdinaryPage{T}.NextOffset"/> until it is null.</remarks>
    public static LinearExpressionPage<GLCharacterFactor, GLJordanClass, GLCharacterTerm> ExpressionPage(
        this LinearCharacterSelector<GLCharacterFactor, GLJordanClass, GLCharacterExpression> selector,
        string characterId, string classId, int offset = 0, int limit = 32)
    {
        ArgumentNullException.ThrowIfNull(selector);
        return selector.ReadPage(characterId, classId, offset, limit, static expression => expression.Terms);
    }

    /// <summary>Reads GU terms for two family IDs at a zero-based offset with a positive page limit.</summary>
    /// <remarks>Each page preserves signed norm arguments in the original order. The selector's
    /// expansion budget applies to the whole expression, including terms outside this window.</remarks>
    public static LinearExpressionPage<GUCharacterFactor, GUJordanClass, GUCharacterTerm> ExpressionPage(
        this LinearCharacterSelector<GUCharacterFactor, GUJordanClass, GUCharacterExpression> selector,
        string characterId, string classId, int offset = 0, int limit = 32)
    {
        ArgumentNullException.ThrowIfNull(selector);
        return selector.ReadPage(characterId, classId, offset, limit, static expression => expression.Terms);
    }
}
