namespace Chevie;

/// <summary>An eligible finite half-spin image and the diagonal action on packet indices.</summary>
public sealed class HalfSpinCharacterKernel
{
    /// <summary>Half-spin quotient η in weight-lattice order.</summary>
    public int Quotient { get; }
    /// <summary>Index of the killed volume, η + dimension/4 modulo two.</summary>
    public int VolumeIndex { get; }
    /// <summary>Ordered diagonal orbits. Null when an unequal return needs a cocycle mark.</summary>
    public IReadOnlyList<IReadOnlyList<int>>? Orbits { get; }

    internal HalfSpinCharacterKernel(int quotient, int volumeIndex, IReadOnlyList<IReadOnlyList<int>>? orbits) =>
        (Quotient, VolumeIndex, Orbits) = (quotient, volumeIndex, orbits);
}

// ReturnAction.ts and SpinOrbits.ts (MIT, PROVENANCE.md). The cocycle
// marks the unscaled h. It is independent of the scalar on the center.
internal static class SpinCharacterAction
{
    private static IReadOnlyList<IReadOnlyList<int>> Freeze(params int[][] groups) =>
        Array.AsReadOnly(groups.Select(g => (IReadOnlyList<int>)Array.AsReadOnly(g)).ToArray());

    internal static (int? Cocycle, int Diagonal) Return(SpinSpectrum s)
    {
        if (s.Kind != SpinCharacterKind.Paired || s.CoveringSign == 1 || !s.Disconnected)
            return (null, 1);
        var symbol = s.First.Symbol;
        var defect = symbol.Upper.Count - symbol.Lower.Count;
        var planes = symbol.Rank - defect * defect / 4;
        var relative = UnitaryTypeA.TwoRunnerData(s.Exceptional).Rank;
        var cocycle = (planes + relative) % 2;
        if (defect == 0 && SpinVolumeCongruence.ReturnOffset(s) == 2) cocycle ^= 1;
        var diagonal = s.Catalog.Field.MinusPower(planes) * Parity(planes + relative);
        return (cocycle, diagonal);
    }

    private static int Parity(int exponent) => exponent % 2 == 0 ? 1 : -1;

    internal static IReadOnlyList<IReadOnlyList<int>>? Permutations(SpinSpectrum s, int? cocycle)
    {
        if (cocycle == null) return null;
        if (s.OrderedCocycle == null || cocycle is not (0 or 1))
            throw new ArgumentException("Use a binary cocycle only for an unequal nonsquare D return.", nameof(cocycle));
        var sign = s.Diagonal * Parity(cocycle.Value);
        return Freeze(Image(sign), Image(-sign));

        int[] Image(int comparison)
        {
            var u = comparison < 0 ? 1 : 0;
            var v = s.First.WittSign * comparison < 0 ? 1 : 0;
            return [2 + u, 3 - u, v, 1 - v];
        }
    }

    internal static IReadOnlyList<IReadOnlyList<int>>? Orbits(SpinSpectrum s, int rho,
        IReadOnlyList<IReadOnlyList<int>>? permutations)
    {
        if (s.Kind != SpinCharacterKind.Paired)
            return s.RowCount == 1 ? Freeze([0]) : Freeze([0, 1]);
        if (s.OrderedCocycle.HasValue)
            return permutations == null ? null : Freeze([0, permutations[rho][0]], [1, permutations[rho][1]]);

        var sign = Parity(s.Orbits.OppositeSize / 2 + rho);
        if (s.CoveringSign == -1 || s.First.Rank == 0)
            return sign * s.Orientation == 1 ? Freeze([0], [1]) : Freeze([0, 1]);
        if (s.First.IsDegenerate)
            return sign == 1 ? Freeze([0], [1], [2, 3]) : Freeze([0, 1], [2], [3]);
        return rho == 0 ? Freeze([0, 2], [1, 3]) : Freeze([0, 3], [1, 2]);
    }
}
