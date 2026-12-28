namespace Chevie;

// Waldspurger §2.1 via TsChevie ClassicalSymbolExpansion.ts and
// OrderedSymbolExpansion.ts (MIT, see PROVENANCE.md).
/// <summary>An ordered even symbol for an orthogonal row at dual −1 in Sp.</summary>
/// <remarks>
/// The two beta sets retain their supplied order, including at defect zero.
/// Transposing distinct rows selects the diagonal conjugate. Equal rows
/// specify a single ordered Sp label. Common shifts preserve the character.
/// </remarks>
public class SpOrthogonalSymbol
{
    internal SpSymbolFourier Family { get; }

    /// <summary>First increasing beta set in the chosen extension.</summary>
    public IReadOnlyList<int> Upper { get; }

    /// <summary>Second increasing beta set in the chosen extension.</summary>
    public IReadOnlyList<int> Lower { get; }

    /// <summary>Half the dimension of the negative space in the dual group.</summary>
    public int Rank { get; }

    /// <summary>+1 for split and −1 for nonsplit, given by (−1) to half the row-length difference.</summary>
    public int WittSign { get; }

    /// <summary>True if at most two entries occur in just one row.</summary>
    public bool IsUniform => Family.IsUniform;

    /// <summary>Copies the ordered beta sets and derives the rank and Witt sign.</summary>
    /// <exception cref="ArgumentNullException">A row is null.</exception>
    /// <exception cref="ArgumentException">Entries are negative or fail to increase strictly, the defect is odd or the rank is invalid.</exception>
    public SpOrthogonalSymbol(IReadOnlyList<int> upper, IReadOnlyList<int> lower)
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
        Family = new(Upper, Lower);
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
}
