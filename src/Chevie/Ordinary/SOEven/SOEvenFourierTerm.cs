namespace Chevie;

/// <summary>One signed torus cycle in an even SO Jordan expansion.</summary>
/// <param name="Length">Cycle length in defining pairs.</param>
/// <param name="Sign">Return sign +1 or −1.</param>
/// <param name="Factor">Nonnegative free-factor index, −2 for the paired positive core, −1 for the remaining core.</param>
/// <param name="RelativeLength">Length over the inducing factor's return field.</param>
public readonly record struct SOEvenExpansionCycle(int Length, int Sign, int Factor, int RelativeLength)
{
    internal static SOEvenExpansionCycle[] From(Bipartition pair, int factor) =>
        pair.Positive.Select(k => new SOEvenExpansionCycle(k, 1, factor, k))
            .Concat(pair.Negative.Select(k => new SOEvenExpansionCycle(k, -1, factor, k))).ToArray();
}

/// <summary>A rational Fourier/Jordan coefficient and its marked signed cycles.</summary>
/// <remarks>The coefficient includes the global Lusztig induction sign.
/// Local Green traces, spinor phases and class-dependent transport are applied later.</remarks>
public sealed class SOEvenFourierTerm
{
    /// <summary>Exact rational weight before localization on a Jordan class.</summary>
    public Rational Coefficient { get; }
    /// <summary>Single-core height, zero for paired columns with explicit defects.</summary>
    public int Height { get; }
    /// <summary>Signed defects on the positive and negative class spaces, or empty for a single-core column.</summary>
    public IReadOnlyList<int> Defects { get; }
    /// <summary>Whether the torus frame reverses, including the unitary Levi correction.</summary>
    public bool ReverseOrthogonalFrame { get; }
    /// <summary>Cycles in fixed-core order followed by free-factor order.</summary>
    public IReadOnlyList<SOEvenExpansionCycle> Cycles { get; }
    /// <summary>Whether this column requires a nonprincipal localized trace.</summary>
    public bool IsNonuniform => Height != 0 || Defects.Count != 0;
    /// <summary>The defect contributes the quadratic sign of −1 before class-dependent spinor signs.</summary>
    public bool DefectQuadraticMinusOne => Math.Abs(Defects.Count == 0 ? Height : Defects[0]) % 4 == 2;

    internal SOEvenFourierTerm(Rational coefficient, IEnumerable<SOEvenExpansionCycle> cycles,
        int height = 0, IEnumerable<int>? defects = null, bool reverse = false) =>
        (Coefficient, Cycles, Height, Defects, ReverseOrthogonalFrame) = (coefficient,
            Array.AsReadOnly(cycles.ToArray()), height, Array.AsReadOnly(defects?.ToArray() ?? []), reverse);
}
