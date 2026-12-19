namespace Chevie;

// Waldspurger §2.1 via TsChevie ClassicalSymbolExpansion.ts and
// OrderedSymbolExpansion.ts (MIT, see PROVENANCE.md).
/// <summary>An ordered even symbol for a uniform orthogonal row at dual −1 in Sp.</summary>
/// <remarks>
/// The two beta sets retain their supplied order, including at defect zero.
/// Transposing distinct rows selects the diagonal conjugate. Equal rows
/// specify a single ordered Sp label. Common shifts preserve the character.
/// </remarks>
public sealed class SpUniformOrthogonalSymbol
{
    private readonly int[] singles;
    private readonly int[] doubles;

    /// <summary>First increasing beta set in the chosen extension.</summary>
    public IReadOnlyList<int> Upper { get; }

    /// <summary>Second increasing beta set in the chosen extension.</summary>
    public IReadOnlyList<int> Lower { get; }

    /// <summary>Half the dimension of the negative space in the dual group.</summary>
    public int Rank { get; }

    /// <summary>+1 for split and −1 for nonsplit, given by (−1) to half the row-length difference.</summary>
    public int WittSign { get; }

    /// <summary>Copies the ordered beta sets and derives the rank and Witt sign.</summary>
    /// <exception cref="ArgumentNullException">A row is null.</exception>
    /// <exception cref="ArgumentException">Entries are negative or fail to increase strictly, the defect is odd or the rank is invalid.</exception>
    /// <exception cref="NotSupportedException">More than two entries occur in exactly one row.</exception>
    public SpUniformOrthogonalSymbol(IReadOnlyList<int> upper, IReadOnlyList<int> lower)
    {
        Upper = Snapshot(upper, nameof(upper));
        Lower = Snapshot(lower, nameof(lower));
        var defect = Upper.Count - Lower.Count;
        if (defect % 2 != 0) throw new ArgumentException("The dual −1 symbol must have even defect.");
        WittSign = defect % 4 == 0 ? 1 : -1;
        var half = (Upper.Count + (long)Lower.Count) / 2;
        var rank = Upper.Sum(x => (long)x) + Lower.Sum(x => (long)x) - half * (half - 1);
        if (rank < 1 || rank > int.MaxValue)
            throw new ArgumentException("The orthogonal symbol must have positive rank representable as an integer.");
        Rank = (int)rank;
        doubles = Upper.Intersect(Lower).ToArray();
        singles = Upper.Concat(Lower).Except(doubles).Order().ToArray();
        if (singles.Length > 2)
            throw new NotSupportedException("Uniform orthogonal symbols have zero or two single entries.");
    }

    private static IReadOnlyList<int> Snapshot(IReadOnlyList<int> row, string parameter)
    {
        ArgumentNullException.ThrowIfNull(row, parameter);
        var copy = row.ToArray();
        for (var i = 0; i < copy.Length; i++)
            if (copy[i] < 0 || i > 0 && copy[i] <= copy[i - 1])
                throw new ArgumentException("Beta sets must be strictly increasing and nonnegative.", parameter);
        return Array.AsReadOnly(copy);
    }

    // Distribute the singles in increasing order, trying the upper row first.
    // With two singles, the alternating reference subset consists of the second.
    internal IEnumerable<(Bipartition Pair, int HalfDefect, Rational Weight)> FourierColumns(int maximumTerms)
    {
        if (singles.Length == 0)
        {
            var parts = Partition(doubles);
            yield return (new(parts, parts), 0, Rational.One);
            yield break;
        }
        if (maximumTerms < 4) throw new InvalidOperationException("The Fourier family exceeds maximumTerms.");
        var first = Upper.Contains(singles[0]);
        var second = !Upper.Contains(singles[1]);
        foreach (var firstOnTop in new[] { true, false })
        foreach (var secondOnTop in new[] { true, false })
        {
            var top = doubles.ToList();
            var bottom = doubles.ToList();
            (firstOnTop ? top : bottom).Add(singles[0]);
            (secondOnTop ? top : bottom).Add(singles[1]);
            var b = (top.Count - bottom.Count) / 2;
            // |M||N| + |M ∩ N| reduces to the two cross products modulo two.
            var negate = (first && !secondOnTop) ^ (second && firstOnTop);
            if (b < 0) (top, bottom) = (bottom, top);
            yield return (new(Partition(top), Partition(bottom)), b, new Rational(negate ? -1 : 1, 2));
        }

        static int[] Partition(IEnumerable<int> row) =>
            row.Order().Select((entry, i) => entry - i).Where(x => x > 0).Reverse().ToArray();
    }
}
