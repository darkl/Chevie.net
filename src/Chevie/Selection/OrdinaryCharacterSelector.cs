namespace Chevie;

/// <summary>Opens symbolic catalogs of ordinary irreducible characters and conjugacy classes.</summary>
public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens the GL(n, q) primary catalog under x ↦ x^q.</summary>
    /// <param name="dimension">Positive natural dimension n.</param>
    /// <param name="maximumTerms">Positive bound on torus choices and matched points per expression.</param>
    /// <exception cref="ArgumentOutOfRangeException">Either argument is nonpositive.</exception>
    public static LinearCharacterSelector<GLCharacterFactor, GLJordanClass, GLCharacterExpression> GL(
        int dimension, int maximumTerms = 100_000) =>
        new("gl", dimension, maximumTerms, slots =>
        {
            var label = new GLJordanClass(dimension, slots.Select((s, i) =>
                new GLPrimary(Name('x', i), s.Degree, s.Partition)).ToArray());
            var factors = slots.Select((s, i) => new GLCharacterFactor(Name('k', i), s.Degree, s.Partition)).ToArray();
            return (label, label.Data, factors, factors.Select(f => f.Data).ToArray());
        }, static (label, factors, limit) => new(label, factors, limit),
            static (expression, q, phases, exponents) => expression.Specialize(q, phases, exponents));

    /// <summary>Opens the GU(n, q) isometry group catalog under x ↦ x^(−q).</summary>
    /// <param name="dimension">Positive Hermitian dimension n.</param>
    /// <param name="maximumTerms">Positive bound on torus choices and matched points per expression.</param>
    /// <exception cref="ArgumentOutOfRangeException">Either argument is nonpositive.</exception>
    public static LinearCharacterSelector<GUCharacterFactor, GUJordanClass, GUCharacterExpression> GU(
        int dimension, int maximumTerms = 100_000) =>
        new("gu", dimension, maximumTerms, slots =>
        {
            var label = new GUJordanClass(dimension, slots.Select((s, i) =>
                new GUPrimary(Name('x', i), s.Degree, s.Partition)).ToArray());
            var factors = slots.Select((s, i) => new GUCharacterFactor(Name('k', i), s.Degree, s.Partition)).ToArray();
            return (label, label.Data, factors, factors.Select(f => f.Data).ToArray());
        }, static (label, factors, limit) => new(label, factors, limit),
            static (expression, q, phases, exponents) => expression.Specialize(q, phases, exponents));

    internal static string Name(char prefix, int index) => FormattableString.Invariant($"{prefix}{index + 1}");
}
